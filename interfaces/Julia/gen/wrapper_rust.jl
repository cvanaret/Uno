# Script to parse Uno headers and generate Rust FFI bindings (uno-solver-sys/src/ffi.rs).
#
# ffi.rs contains:
#   - the prologue (prologue_rust.rs): the callback type aliases, maintained manually;
#   - the type of uno_int, read from uno_int.h;
#   - all the constants of Uno_C_API.h, read from the header (never maintained manually);
#   - the extern "C" declarations of all the uno_* functions, generated with Clang.jl.
using Clang
using Clang.Generators
using Clang.LibClang

# Callback typedef names (defined in prologue_rust.rs). C accepts a null function pointer for every callback, so the
# callbacks are always wrapped in Option<> in the extern "C" declarations (null pointer optimization: same ABI)
const CALLBACKS = String[
  "uno_objective_callback",
  "uno_objective_gradient_callback",
  "uno_constraints_callback",
  "uno_constraints_jacobian_callback",
  "uno_lagrangian_hessian_callback",
  "uno_constraints_jacobian_operator_callback",
  "uno_constraints_jacobian_transposed_operator_callback",
  "uno_lagrangian_hessian_operator_callback",
  "uno_notify_acceptable_iterate_callback",
  "uno_termination_callback",
  "uno_logger_stream_callback",
]

# Opaque typedefs (defined in prologue_rust.rs) that are kept by name
const OPAQUE_TYPEDEFS = String[
  "uno_options_iterator",
]

const C_TO_RUST_INT = Dict(
  "int8_t"   => "i8",
  "int16_t"  => "i16",
  "int32_t"  => "i32",
  "int64_t"  => "i64",
  "uint8_t"  => "u8",
  "uint16_t" => "u16",
  "uint32_t" => "u32",
  "uint64_t" => "u64",
  "int"      => "c_int",
  "long"     => "c_long",
)

# libclang reports a typedef name (uno_int, the callbacks) as CXType_Elaborated up to LLVM 21, and as
# CXType_Typedef from LLVM 22 (ElaboratedType was removed from Clang)
is_typedef_kind(k) = k == Clang.CXType_Elaborated || k == Clang.CXType_Typedef

const INTEGER_KINDS = (Clang.CXType_Int, Clang.CXType_UInt, Clang.CXType_Long, Clang.CXType_ULong,
  Clang.CXType_LongLong, Clang.CXType_ULongLong)

# ----------------------------------------------------------------
# Read uno_int.h and return the Rust primitive type for uno_int
# ----------------------------------------------------------------
function extract_uno_int_rust(include_dir)
  uno_int_h = joinpath(include_dir, "uno_int.h")
  text = read(uno_int_h, String)
  m = match(r"typedef\s+(\w+)\s+uno_int\s*;", text)
  m === nothing && error("Cannot find 'typedef ... uno_int' in $uno_int_h")
  c_type = m[1]
  haskey(C_TO_RUST_INT, c_type) || error("Unknown C type '$c_type' for uno_int")
  return C_TO_RUST_INT[c_type]
end

# ----------------------------------------------------------------
# Read the constants of Uno_C_API.h ("static const <type> <name> = <value>;"), in the order of the header
# ----------------------------------------------------------------
function extract_constants_rust(header_path)
  header = read(header_path, String)
  constants = String[]
  for m in eachmatch(r"static\s+const\s+(uno_int|char)\s+(\w+)\s*(\[\])?\s*=\s*([^;]+?)\s*;", header)
    c_type, name, is_array, value = m[1], m[2], m[3] !== nothing, m[4]
    if c_type == "uno_int"
      occursin(r"^-?\d+$", value) || error("Unexpected value '$value' for the constant $name")
      push!(constants, "pub const $name: uno_int = $value;")
    elseif is_array
      occursin(r"^\"[^\"\\]*\"$", value) || error("Unexpected value '$value' for the constant $name")
      push!(constants, "pub const $name: &CStr = c$value;")
    else
      occursin(r"^'[^'\\]'$", value) || error("Unexpected value '$value' for the constant $name")
      push!(constants, "pub const $name: c_char = b$value as c_char;")
    end
  end
  isempty(constants) && error("No constant found in $header_path")
  return constants
end

# ----------------------------------------------------------------
# Map a Clang type → Rust type string for extern "C" declarations
# ----------------------------------------------------------------
function cltype_to_rust(t, spell::String)
  k = Clang.kind(t)

  # typedef names: uno_int, callbacks or opaque typedefs
  if is_typedef_kind(k)
    spell in CALLBACKS && return "Option<$spell>"
    spell in OPAQUE_TYPEDEFS && return spell
    ct = Clang.getCanonicalType(t)
    ck = Clang.kind(ct)
    ck in INTEGER_KINDS && return "uno_int"
    ck == Clang.CXType_Double && return "f64"
    ck == Clang.CXType_Bool && return "bool"
    error("Unsupported typedef '$spell'")
  end

  # primitive by-value types
  k in (Clang.CXType_Int, Clang.CXType_UInt) && return "c_int"
  k == Clang.CXType_Double && return "f64"
  k == Clang.CXType_Bool && return "bool"
  k in (Clang.CXType_Char_S, Clang.CXType_Char_U) && return "c_char"

  # pointer types
  if k == Clang.CXType_Pointer
    pt = Clang.getPointeeType(t)
    pk = Clang.kind(pt)
    is_const = occursin("const", spell)

    # pointer to pointer (e.g. const char** output arguments): the outer pointer is written by the C function
    if pk == Clang.CXType_Pointer
      return "*mut " * cltype_to_rust(pt, Clang.spelling(pt))
    end
    if is_typedef_kind(pk)
      ptspell = Clang.spelling(pt)
      ptspell in CALLBACKS && error("Unsupported pointer to callback '$ptspell'")
      ptspell in OPAQUE_TYPEDEFS && return "*mut $ptspell"
      ck = Clang.kind(Clang.getCanonicalType(pt))
      ck in INTEGER_KINDS && return is_const ? "*const uno_int" : "*mut uno_int"
      error("Unsupported pointer to typedef '$ptspell'")
    end
    pk == Clang.CXType_Void && return is_const ? "*const c_void" : "*mut c_void"
    pk == Clang.CXType_Double && return is_const ? "*const f64" : "*mut f64"
    pk in (Clang.CXType_Char_S, Clang.CXType_Char_U) && return is_const ? "*const c_char" : "*mut c_char"
    pk == Clang.CXType_Bool && return is_const ? "*const bool" : "*mut bool"
    pk in (Clang.CXType_Int, Clang.CXType_UInt) && return is_const ? "*const c_int" : "*mut c_int"
    error("Unsupported pointer type '$spell'")
  end

  error("Unsupported type '$spell'")
end

# ----------------------------------------------------------------
# Map a Clang return type → Rust return type string (nothing = void)
# ----------------------------------------------------------------
function rettype_to_rust(t)
  Clang.kind(t) == Clang.CXType_Void && return nothing
  return cltype_to_rust(t, Clang.spelling(t))
end

# ----------------------------------------------------------------
# Pre-computed structs
# ----------------------------------------------------------------
struct RustArgInfo
  name  :: String
  rtype :: String
end

struct RustFuncInfo
  name :: String
  ret  :: Union{String, Nothing}  # nothing = void
  args :: Vector{RustArgInfo}
end

# ----------------------------------------------------------------
# Collect all uno_* function declarations in one pass
# ----------------------------------------------------------------
function collect_funcs(root)
  funcs = RustFuncInfo[]
  for child in Clang.children(root)
    k    = Clang.kind(child)
    name = Clang.spelling(child)
    if k == Clang.CXCursor_FunctionDecl && startswith(name, "uno_")
      ret_t  = Clang.getCursorResultType(child)
      ret    = rettype_to_rust(ret_t)
      clargs = Clang.get_function_args(child)
      args   = map(clargs) do a
        aname = Clang.spelling(a)
        at    = Clang.getCursorType(a)
        spell = Clang.spelling(at)
        RustArgInfo(aname, cltype_to_rust(at, spell))
      end
      push!(funcs, RustFuncInfo(name, ret, collect(args)))
    end
  end
  return funcs
end

# ----------------------------------------------------------------
# Emit one extern "C" function declaration
# ----------------------------------------------------------------
const RUST_MAX_COL = 100

function gen_one_fn(io, f::RustFuncInfo, trailing_blank::Bool)
  println(io, "    // $(f.name)")
  ret_str = f.ret === nothing ? "" : " -> $(f.ret)"

  if isempty(f.args)
    println(io, "    pub fn $(f.name)()$ret_str;")
  else
    args_inline = join(["$(a.name): $(a.rtype)" for a in f.args], ", ")
    oneliner    = "    pub fn $(f.name)($args_inline)$ret_str;"
    if length(oneliner) <= RUST_MAX_COL
      println(io, oneliner)
    else
      println(io, "    pub fn $(f.name)(")
      for a in f.args
        println(io, "        $(a.name): $(a.rtype),")
      end
      println(io, "    )$ret_str;")
    end
  end

  trailing_blank && println(io, "")
end

# ----------------------------------------------------------------
# Generate the constants
# ----------------------------------------------------------------
function gen_constants(io, constants)
  println(io, "// ─────────────────────────────────────────────")
  println(io, "// Constants (from Uno_C_API.h)")
  println(io, "// ─────────────────────────────────────────────")
  println(io, "")
  for c in constants
    println(io, c)
  end
end

# ----------------------------------------------------------------
# Generate the extern "C" block
# ----------------------------------------------------------------
function gen_extern_c(io, funcs)
  println(io, "// ─────────────────────────────────────────────")
  println(io, "// extern \"C\" declarations")
  println(io, "// ─────────────────────────────────────────────")
  println(io, "")
  # Windows: the release binaries contain libuno.dll (MinGW) without an import library usable by MSVC: raw-dylib
  println(io, "#[cfg_attr(not(windows), link(name = \"uno\"))]")
  println(io, "#[cfg_attr(windows, link(name = \"libuno\", kind = \"raw-dylib\"))]")
  println(io, "extern \"C\" {")
  for (i, f) in enumerate(funcs)
    gen_one_fn(io, f, i < length(funcs))
  end
  println(io, "}")
end

# ----------------------------------------------------------------
# Entry point
# ----------------------------------------------------------------
function main_rust()
  include_dir = joinpath(@__DIR__, "..", "..", "C")
  header_path = joinpath(include_dir, "Uno_C_API.h")

  uno_int_rust = extract_uno_int_rust(include_dir)
  constants = extract_constants_rust(header_path)

  args = get_default_args()
  push!(args, "-I$include_dir")

  ctx  = create_context([header_path], args)
  tu   = ctx.trans_units[1]
  root = Clang.getTranslationUnitCursor(tu)

  funcs = GC.@preserve ctx tu collect_funcs(root)

  rust_dir = joinpath(@__DIR__, "..", "..", "Rust", "uno-solver-sys", "src")
  out_path = joinpath(rust_dir, "ffi.rs")

  open(out_path, "w") do io
    # Inject prologue with uno_int type at the marker
    prologue = read(joinpath(@__DIR__, "prologue_rust.rs"), String)
    marker   = "//--- UNO_INT_TYPE ---\n"
    idx      = findfirst(marker, prologue)
    idx === nothing && error("Marker '$marker' not found in prologue_rust.rs")
    print(io, prologue[1:first(idx)-1])
    println(io, "pub type uno_int = $uno_int_rust;")
    print(io, prologue[last(idx)+1:end])
    println(io, "")
    gen_constants(io, constants)
    println(io, "")
    gen_extern_c(io, funcs)
  end

  println("Generated: $out_path")
end

# If run as a script with `julia wrapper_rust.jl`
if abspath(PROGRAM_FILE) == @__FILE__
  main_rust()
end
