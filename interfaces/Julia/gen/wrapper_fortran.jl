# Script to parse Uno headers and generate Fortran interfaces.
using Clang
using Clang.Generators
using Clang.LibClang

# Set of callback typedef names (used to map to type(c_funptr) in function arguments)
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
  "uno_evaluation_workspace_destructor",
]

# ----------------------------------------------------------------
# Hardcoded prologue for uno_c.f90:
#   - uno_int definition
#   - all constants
#   - all abstract interfaces for callbacks
#
# These require semantic knowledge that Clang cannot fully provide.
# ----------------------------------------------------------------

# ----------------------------------------------------------------
# Pre-computed type info structs (must be defined before any use)
# ----------------------------------------------------------------
struct ArgInfo
  name             :: String
  ftype            :: String   # e.g. "real(c_double)"
  suffix           :: String   # e.g. ", value" or "(*)" or ""
  is_string        :: Bool     # true if original C type is char*
  is_output        :: Bool     # true if non-const pointer to a number, written by the C function
  is_output_string :: Bool     # true if original C type is const char** (string written by the C function)
end
ArgInfo(name, ftype, suffix, is_string) = ArgInfo(name, ftype, suffix, is_string, false, false)

struct FuncInfo
  name          :: String
  ret_ftype     :: String   # e.g. "logical(c_bool)" or "void"
  is_void       :: Bool
  ret_is_string :: Bool     # true if C return type is char*
  args          :: Vector{ArgInfo}
end

const C_TO_FORTRAN_KIND = Dict(
  "int8_t"   => "c_int8_t",
  "int16_t"  => "c_int16_t",
  "int32_t"  => "c_int32_t",
  "int64_t"  => "c_int64_t",
  "uint8_t"  => "c_int8_t",
  "uint16_t" => "c_int16_t",
  "uint32_t" => "c_int32_t",
  "uint64_t" => "c_int64_t",
  "int"      => "c_int",
  "long"     => "c_long",
)

function extract_uno_version(include_dir)
  header = read(joinpath(include_dir, "Uno_C_API.h"), String)
  function extract(name)
    m = match(Regex("#define\\s+$name\\s+(\\d+)"), header)
    m === nothing && error("Cannot find '$name' in Uno_C_API.h")
    return parse(Int, m[1])
  end
  return extract("UNO_VERSION_MAJOR"), extract("UNO_VERSION_MINOR"), extract("UNO_VERSION_PATCH")
end

function extract_uno_int_kind(include_dir)
  uno_int_h = joinpath(include_dir, "uno_int.h")
  text = read(uno_int_h, String)
  m = match(r"typedef\s+(\w+)\s+uno_int\s*;", text)
  m === nothing && error("Cannot find 'typedef ... uno_int' in $uno_int_h")
  c_type = m[1]
  haskey(C_TO_FORTRAN_KIND, c_type) || error("Unknown C type '$c_type' for uno_int")
  return C_TO_FORTRAN_KIND[c_type]
end

# libclang reports a typedef name (uno_int, the callbacks) as CXType_Elaborated up to LLVM 21, and as
# CXType_Typedef from LLVM 22 (ElaboratedType was removed from Clang)
is_typedef_kind(k) = k == Clang.CXType_Elaborated || k == Clang.CXType_Typedef

# names of the double* arguments that are scalar outputs (the other double* arguments are arrays)
const DOUBLE_SCALAR_OUTPUTS = String[
  "option_value",
  "objective_multiplier",
  "solution_objective",
  "primal_component",
  "constraint_dual_component",
  "lower_bound_dual_component",
  "upper_bound_dual_component",
  "primal_feasibility",
  "stationarity",
  "complementarity",
  "solve_time",
]

# whether a function has an output argument (filled by collect_funcs)
const HAS_OUTPUTS = Dict{String,Bool}()

function is_string_arg(t)
  k = Clang.kind(t)
  if k == Clang.CXType_Pointer
    pt = Clang.getPointeeType(t)
    pk = Clang.kind(pt)
    return pk in (Clang.CXType_Char_S, Clang.CXType_Char_U)
  end
  return false
end

# Write a Fortran statement, wrapping long lines at max_col characters using '&'
const FORTRAN_MAX_COL = 90

function println_wrapped(io, line::String, continuation_indent::String = "   ")
  if length(line) <= FORTRAN_MAX_COL
    println(io, line)
    return
  end
  pos = FORTRAN_MAX_COL - 2
  while pos > 1 && line[pos] != ','
    pos -= 1
  end
  if pos <= 1
    println(io, line)
    return
  end
  println(io, line[1:pos] * " &")
  println_wrapped(io, continuation_indent * lstrip(line[pos+1:end]), continuation_indent)
end

# Emit a function/subroutine statement, handling line breaks correctly.
# Breaks at result(...) if the full line is too long but args alone fit,
# then falls back to comma-breaking within the arg list.
# cont_indent : indent for bind(C,...) and result(...) continuation lines
# with_amp    : whether to append ' &' (set false for wrapper subprograms)
function emit_subprogram_header(io, base_indent, name, joined, rname, cont_indent; with_amp=true)
  kind        = rname !== nothing ? "function" : "subroutine"
  args_indent = " " ^ length("$base_indent$kind $name(")
  amp         = with_amp ? " &" : ""

  if rname !== nothing && with_amp
    # bind(C,...) follows: always put result(...) on its own line for consistency
    line1 = "$base_indent$kind $name($joined) &"
    println_wrapped(io, line1, args_indent)
    println(io, "$(cont_indent)result($rname)$amp")
  else
    # Wrapper (no bind): break only when needed
    result_clause = rname !== nothing ? " result($rname)" : ""
    full = "$base_indent$kind $name($joined)$result_clause$amp"
    if length(full) <= FORTRAN_MAX_COL
      println(io, full)
      return
    end
    line1 = "$base_indent$kind $name($joined) &"
    println_wrapped(io, line1, args_indent)
    rname !== nothing && println(io, "$(cont_indent)result($rname)$amp")
  end
end

function name_to_result(fname, ret_ftype="")
  r = replace(fname, r"^uno_" => "")
  # functions that write their result into output arguments return a status code
  ret_ftype == "integer(uno_int)" && get(HAS_OUTPUTS, fname, false) && return "status"
  # uno_get_xxx → strip get_ prefix (takes priority over success naming)
  r2 = replace(r, r"^get_" => "")
  r2 != r && return r2
  ret_ftype == "logical(c_bool)" && return "success"
  # functions that set options or build a model (or set a property of a handle, e.g. evaluation_context_set_workspace)
  # return a status code
  ret_ftype == "integer(uno_int)" && (occursin(r"(^|_)set_", r) || startswith(r, "reset_") || startswith(r, "load_solver_")) && return "status"
  # functions returning a handle: keep only the noun
  if ret_ftype == "type(c_ptr)"
    for noun in ("solver", "model")
      endswith(r, noun) && return noun
    end
  end
  return r
end

# Extract the import name(s) from a Fortran type string
# e.g. "real(c_double)" → "c_double", "type(c_ptr)" → "c_ptr"
function ftype_to_import(ftype::String)
  m = match(r"\((\w+)\)", ftype)
  m === nothing && return nothing
  return m[1]
end

# Build a minimal import list in order of first appearance in arguments.
# Works on pre-computed ArgInfo strings (no Clang calls needed).
function build_import(args::Vector{ArgInfo}, ret_ftype, is_void)
  order = String[]
  seen  = Set{String}()
  add = function(k)
    k !== nothing && k ∉ seen && (push!(order, k); push!(seen, k))
  end
  for a in args
    ftype = a.is_string ? "character(c_char)" : a.ftype
    add(ftype_to_import(ftype))
  end
  is_void || add(ftype_to_import(ret_ftype))
  return join(order, ", ")
end

# ----------------------------------------------------------------
# Map CLType → Fortran type string (for return values and wrappers)
# ----------------------------------------------------------------
function cltype_to_fortran(t)
  k = Clang.kind(t)
  spell = Clang.spelling(t)

  if is_typedef_kind(k)
    if spell in CALLBACKS
      return ("type(c_funptr)", true)
    end
    ct = Clang.getCanonicalType(t)
    ck = Clang.kind(ct)
    if ck in (Clang.CXType_Int, Clang.CXType_UInt,
               Clang.CXType_Long, Clang.CXType_ULong,
               Clang.CXType_LongLong, Clang.CXType_ULongLong)
      return ("integer(uno_int)", true)
    end
    if ck == Clang.CXType_Double;  return ("real(c_double)", true);   end
    if ck == Clang.CXType_Bool;    return ("logical(c_bool)", true);   end
    if ck == Clang.CXType_Pointer
      pt = Clang.getPointeeType(ct)
      if Clang.kind(pt) == Clang.CXType_FunctionProto
        return ("type(c_funptr)", true)
      end
      return ("type(c_ptr)", true)
    end
    return ("type(c_ptr)", true)
  end

  if k in (Clang.CXType_Int, Clang.CXType_UInt); return ("integer(c_int)", true); end
  if k == Clang.CXType_Double;  return ("real(c_double)", true);  end
  if k == Clang.CXType_Bool;    return ("logical(c_bool)", true); end
  if k in (Clang.CXType_Char_S, Clang.CXType_Char_U)
    return ("character(c_char)", true)
  end
  if k == Clang.CXType_Void; return ("void", true); end

  if k == Clang.CXType_Pointer
    pt = Clang.getPointeeType(t)
    pk = Clang.kind(pt)
    if pk == Clang.CXType_Void;   return ("type(c_ptr)", true);    end
    if pk == Clang.CXType_Double; return ("real(c_double)", false); end
    if pk in (Clang.CXType_Char_S, Clang.CXType_Char_U)
      return ("character(c_char)", false)
    end
    if pk == Clang.CXType_FunctionProto; return ("type(c_funptr)", true); end
    if is_typedef_kind(pk)
      ptspell = Clang.spelling(pt)
      if ptspell in CALLBACKS; return ("type(c_funptr)", true); end
      ct = Clang.getCanonicalType(pt)
      if Clang.kind(ct) in (Clang.CXType_Int, Clang.CXType_UInt)
        return ("integer(uno_int)", false)
      end
      if Clang.kind(ct) == Clang.CXType_FunctionProto
        return ("type(c_funptr)", true)
      end
    end
    return ("type(c_ptr)", true)
  end

  return ("type(c_ptr)", true)
end

# ----------------------------------------------------------------
# Emit arg declarations from pre-computed ArgInfo (no Clang calls)
# ----------------------------------------------------------------
function emit_bind_c_arg(io, indent, a::ArgInfo)
  s = a.suffix
  if s == "(array)"
    println(io, "$(indent)$(a.ftype) :: $(a.name)(*)")
  elseif s == "(scalar)"
    println(io, "$(indent)$(a.ftype) :: $(a.name)")
  elseif s == "(*)"
    println(io, "$(indent)$(a.ftype) :: $(a.name)(*)")
  else
    println(io, "$(indent)$(a.ftype)$s :: $(a.name)")
  end
end

function emit_wrapper_arg(io, a::ArgInfo)
  s = a.suffix
  if s in ("(*)", "(array)", "(scalar)")
    println(io, "   $(a.ftype) :: $(a.name)$(s == "(scalar)" ? "" : "(*)")")
  else
    println(io, "   $(a.ftype)$s :: $(a.name)")
  end
end

# ----------------------------------------------------------------
# Collect function declarations in ONE pass over the cursor tree
# ----------------------------------------------------------------
# Compute ArgInfo from a cursor arg — must be called while Clang ctx is alive
function make_arg_info(arg_cursor, arg_type)
  aname = Clang.spelling(arg_cursor)
  t = arg_type
  k = Clang.kind(t)
  spell = Clang.spelling(t)

  is_str = is_string_arg(t)

  # Determine ftype and suffix
  ftype, suffix = if k in (Clang.CXType_Char_S, Clang.CXType_Char_U)
    "character(c_char)", ", value"
  elseif k == Clang.CXType_Bool
    "logical(c_bool)", ", value"
  elseif k == Clang.CXType_Double
    "real(c_double)", ", value"
  elseif k in (Clang.CXType_Int, Clang.CXType_UInt)
    "integer(c_int)", ", value"
  elseif is_typedef_kind(k)
    if spell in CALLBACKS
      "type(c_funptr)", ", value"
    else
      ct = Clang.getCanonicalType(t)
      ck = Clang.kind(ct)
      if ck in (Clang.CXType_Int, Clang.CXType_UInt)
        "integer(uno_int)", ", value"
      elseif ck == Clang.CXType_Bool
        "logical(c_bool)", ", value"
      elseif ck == Clang.CXType_Double
        "real(c_double)", ", value"
      elseif ck == Clang.CXType_Pointer
        pt = Clang.getPointeeType(ct)
        if Clang.kind(pt) == Clang.CXType_FunctionProto
          "type(c_funptr)", ", value"
        else
          "type(c_ptr)", ", value"
        end
      else
        "type(c_ptr)", ", value"
      end
    end
  elseif k == Clang.CXType_Pointer
    pt = Clang.getPointeeType(t)
    pk = Clang.kind(pt)
    if pk == Clang.CXType_Void
      "type(c_ptr)", ", value"
    elseif pk == Clang.CXType_Double
      "real(c_double)", ""   # array: suffix applied as (*) below
    elseif pk in (Clang.CXType_Char_S, Clang.CXType_Char_U)
      "character(c_char)", ""
    elseif pk == Clang.CXType_FunctionProto
      "type(c_funptr)", ", value"
    elseif pk == Clang.CXType_Bool
      "logical(c_bool)", ""
    elseif pk == Clang.CXType_Pointer && Clang.kind(Clang.getPointeeType(pt)) in (Clang.CXType_Char_S, Clang.CXType_Char_U)
      # const char** output argument: pointer to the string, passed by reference
      return ArgInfo(aname, "type(c_ptr)", "(scalar)", false, false, true)
    elseif pk == Clang.CXType_Pointer
      # uno_model** or uno_solver** output argument (creation functions): the handle, passed by reference
      return ArgInfo(aname, "type(c_ptr)", "(scalar)", false, true, false)
    elseif is_typedef_kind(pk)
      ptspell = Clang.spelling(pt)
      if ptspell in CALLBACKS
        "type(c_funptr)", ", value"
      else
        ct = Clang.getCanonicalType(pt)
        if Clang.kind(ct) in (Clang.CXType_Int, Clang.CXType_UInt)
          # const uno_int* → array input; mutable → scalar output
          if occursin("const", spell)
            "integer(uno_int)", ""
          else
            "integer(uno_int)", ""   # scalar: no (*) added for scalars by convention below
          end
        elseif Clang.kind(ct) == Clang.CXType_FunctionProto
          "type(c_funptr)", ", value"
        else
          "type(c_ptr)", ", value"
        end
      end
    else
      "type(c_ptr)", ", value"
    end
  else
    "type(c_ptr)", ", value"
  end

  # For pointer-to-int: const → array, non-const → scalar
  final_suffix = if ftype == "integer(uno_int)" && suffix == "" && k == Clang.CXType_Pointer
    occursin("const", spell) ? "(array)" : "(scalar)"
  elseif ftype == "logical(c_bool)" && suffix == "" && k == Clang.CXType_Pointer
    "(scalar)"
  elseif ftype == "real(c_double)" && suffix == "" && k == Clang.CXType_Pointer && aname in DOUBLE_SCALAR_OUTPUTS
    "(scalar)"
  elseif suffix == ""
    "(*)"
  else
    suffix
  end

  # output: non-const pointer to a number (not a string)
  is_output = k == Clang.CXType_Pointer && final_suffix in ("(scalar)", "(*)") && !is_str && !occursin("const", spell)
  ArgInfo(aname, ftype, final_suffix, is_str, is_output, false)
end

function collect_funcs(root)
  funcs = FuncInfo[]
  for child in Clang.children(root)
    k = Clang.kind(child)
    name = Clang.spelling(child)
    if k == Clang.CXCursor_FunctionDecl && startswith(name, "uno_")
      ret_cltype = Clang.getCursorResultType(child)
      rk = Clang.kind(ret_cltype)
      is_void = rk == Clang.CXType_Void
      ret_is_string = !is_void && rk == Clang.CXType_Pointer &&
        Clang.kind(Clang.getPointeeType(ret_cltype)) in (Clang.CXType_Char_S, Clang.CXType_Char_U)
      ret_ftype = is_void ? "void" : first(cltype_to_fortran(ret_cltype))
      clang_args = Clang.get_function_args(child)
      clang_types = [Clang.getCursorType(a) for a in clang_args]
      args = [make_arg_info(clang_args[i], clang_types[i]) for i in eachindex(clang_args)]
      push!(funcs, FuncInfo(name, ret_ftype, is_void, ret_is_string, args))
      HAS_OUTPUTS[name] = any(a.is_output || a.is_output_string for a in args)
    end
  end
  return funcs
end

# ----------------------------------------------------------------
# Generate uno_c.f90
# ----------------------------------------------------------------
function gen_uno_c(io, include_dir, funcs)
  println(io, "! Copyright (c) 2026 Alexis Montoison and Charlie Vanaret")
  println(io, "! Licensed under the MIT license. See LICENSE file in the project directory for details.")
  println(io, "")
  println(io, "!==============================================================")
  println(io, "! Fortran interfaces -- uno_c.f90")
  println(io, "!==============================================================")
  println(io, "")

  # Prologue: read prologue_fortran.f90 and inject uno_int + version at markers
  uno_int_kind = extract_uno_int_kind(include_dir)
  major, minor, patch = extract_uno_version(include_dir)
  prologue = read(joinpath(@__DIR__, "prologue_fortran.f90"), String)

  function inject(text, marker, replacement)
    idx = findfirst(marker, text)
    idx === nothing && error("Marker '$marker' not found in prologue_fortran.f90")
    text[1:first(idx)-1] * replacement * text[last(idx)+1:end]
  end

  prologue = inject(prologue, "!--- UNO_INT_KIND ---\n",
    "integer, parameter :: uno_int = $uno_int_kind\n\n")
  prologue = inject(prologue, "!--- UNO_VERSION ---\n",
    "integer(uno_int), parameter :: UNO_VERSION_MAJOR = $major\n" *
    "integer(uno_int), parameter :: UNO_VERSION_MINOR = $minor\n" *
    "integer(uno_int), parameter :: UNO_VERSION_PATCH = $patch\n")
  print(io, prologue)
  println(io, "")

  # C bind(C) interfaces — skip functions that have string args (input or output) or return char*
  non_string = [f for f in funcs if !any(a.is_string || a.is_output_string for a in f.args) && !f.ret_is_string]
  for (i, f) in enumerate(non_string)
    gen_one_c_interface(io, f, i < length(non_string))
  end
end

function gen_one_c_interface(io, f::FuncInfo, trailing_blank=true)
  name   = f.name
  joined = join((a.name for a in f.args), ", ")
  rname  = name_to_result(name, f.ret_ftype)
  imports = build_import(f.args, f.ret_ftype, f.is_void)

  println(io, "!---------------------------------------------")
  println(io, "! $name")
  println(io, "!---------------------------------------------")
  println(io, "interface")
  emit_subprogram_header(io, "   ", name, joined, f.is_void ? nothing : rname, "      ")
  println(io, "      bind(C, name=\"$name\")")
  !isempty(imports) && println(io, "      import :: $imports")

  for a in f.args
    emit_bind_c_arg(io, "      ", a)
  end

  if !f.is_void
    println(io, "      $(f.ret_ftype) :: $rname")
    println(io, "   end function $name")
  else
    println(io, "   end subroutine $name")
  end
  println(io, "end interface")
  trailing_blank && println(io, "")
end

# ----------------------------------------------------------------
# Generate uno_fortran.f90: Fortran-friendly wrappers for string arguments
# ----------------------------------------------------------------

# A Fortran string that contains c_null_char followed by other characters would be silently truncated by the C layer,
# so the wrappers reject it. The wrapper then returns the value that the C function returns when that argument is
# invalid. A single trailing c_null_char (e.g. 'logger'//c_null_char, a common Fortran habit) is accepted and dropped.
# The length is checked by the C layer (at most UNO_MAX_STRING_LENGTH characters). Every string argument of the C API
# must have an entry
const NULL_CHARACTER_FAILURE = Dict(
  ("uno_set_model_name", "name")                     => "UNO_STATUS_INVALID_VALUE",
  ("uno_set_solver_integer_option", "option_name")   => "UNO_STATUS_NOT_FOUND",
  ("uno_set_solver_double_option", "option_name")    => "UNO_STATUS_NOT_FOUND",
  ("uno_set_solver_bool_option", "option_name")      => "UNO_STATUS_NOT_FOUND",
  ("uno_set_solver_string_option", "option_name")    => "UNO_STATUS_NOT_FOUND",
  ("uno_set_solver_string_option", "option_value")   => "UNO_STATUS_INVALID_VALUE",
  ("uno_get_option_type", "option_name")             => "UNO_STATUS_NOT_FOUND",
  ("uno_load_solver_option_file", "file_name")       => "UNO_STATUS_INVALID_FILE",
  ("uno_set_solver_preset", "preset_name")           => "UNO_STATUS_INVALID_VALUE",
  ("uno_get_solver_integer_option", "option_name")   => "UNO_STATUS_NOT_FOUND",
  ("uno_get_solver_double_option", "option_name")    => "UNO_STATUS_NOT_FOUND",
  ("uno_get_solver_bool_option", "option_name")      => "UNO_STATUS_NOT_FOUND",
  ("uno_get_solver_string_option", "option_name")    => "UNO_STATUS_NOT_FOUND",
)

# converts the Fortran string argument "sarg" (without its trailing blanks and a single trailing c_null_char) into the
# null-terminated array "sarg"_c. If "sarg" contains another c_null_char, assigns the failure value to "result_name" and
# returns. The two "if" are nested since Fortran does not short-circuit: sarg(n:n) is invalid for n = 0
function emit_to_c_string(io, f_name, sarg, result_name)
  key = (f_name, sarg)
  haskey(NULL_CHARACTER_FAILURE, key) || error("No failure value for the string argument $sarg of $f_name in NULL_CHARACTER_FAILURE")
  println(io, "   n = len_trim($sarg)")
  println(io, "   if (n > 0) then")
  println(io, "      if ($sarg(n:n) == c_null_char) n = n - 1")
  println(io, "   end if")
  println(io, "   if (index($sarg(1:n), c_null_char) > 0) then")
  println(io, "      $result_name = $(NULL_CHARACTER_FAILURE[key])")
  println(io, "      return")
  println(io, "   end if")
  println(io, "   allocate($(sarg)_c(n+1))")
  println(io, "   do i = 1, n")
  println(io, "      $(sarg)_c(i) = $sarg(i:i)")
  println(io, "   end do")
  println(io, "   $(sarg)_c(n+1) = c_null_char")
end

# computes in "n" the length of the null-terminated string pointed to by "ptr" (associated to the array "arr"). The C
# API guarantees at most UNO_MAX_STRING_LENGTH characters: at most UNO_MAX_STRING_LENGTH + 1 characters are read
function emit_bounded_length(io, indent, ptr, arr)
  println(io, "$(indent)call c_f_pointer($ptr, $arr, [UNO_MAX_STRING_LENGTH + 1])")
  println(io, "$(indent)n = 0")
  println(io, "$(indent)do while (n < UNO_MAX_STRING_LENGTH)")
  println(io, "$(indent)   if ($arr(n+1) == c_null_char) exit")
  println(io, "$(indent)   n = n + 1")
  println(io, "$(indent)end do")
end
function gen_uno_fortran(io, funcs)
  println(io, "! Copyright (c) 2026 Alexis Montoison and Charlie Vanaret")
  println(io, "! Licensed under the MIT license. See LICENSE file in the project directory for details.")
  println(io, "")
  println(io, "!==============================================================")
  println(io, "! Fortran interfaces -- uno_fortran.f90")
  println(io, "!==============================================================")

  for f in funcs
    if f.ret_is_string
      gen_char_ptr_return_wrapper(io, f)
    elseif any(a.is_output_string for a in f.args)
      gen_string_output_wrapper(io, f)
    elseif any(a.is_string for a in f.args)
      gen_one_string_wrapper(io, f, [a.name for a in f.args if a.is_string])
    end
  end
end

function gen_one_string_wrapper(io, f::FuncInfo, string_arg_names)
  name        = f.name
  joined      = join((a.name for a in f.args), ", ")
  result_name = name_to_result(name, f.ret_ftype)
  c_name      = name * "_c"
  imports     = build_import(f.args, f.ret_ftype, f.is_void)

  println(io, "")
  println(io, "!---------------------------------------------")
  println(io, "! $name")
  println(io, "!---------------------------------------------")

  emit_subprogram_header(io, "", name, joined, f.is_void ? nothing : result_name, "   "; with_amp=false)

  for a in f.args
    if a.is_string
      println(io, "   character(len=*) :: $(a.name)")
    else
      emit_wrapper_arg(io, a)
    end
  end

  !f.is_void && println(io, "   $(f.ret_ftype) :: $result_name")

  for sarg in string_arg_names
    println(io, "   character(c_char), allocatable :: $(sarg)_c(:)")
  end
  println(io, "   integer :: i, n")
  println(io, "")

  # Inner C interface
  println(io, "   interface")
  if f.is_void
    emit_subprogram_header(io, "      ", c_name, joined, nothing, "         ")
    println(io, "         bind(C, name=\"$name\")")
    !isempty(imports) && println(io, "         import :: $imports")
    for a in f.args
      if a.is_string
        println(io, "         character(c_char) :: $(a.name)(*)")
      else
        emit_bind_c_arg(io, "         ", a)
      end
    end
    println(io, "      end subroutine $c_name")
  else
    emit_subprogram_header(io, "      ", c_name, joined, result_name, "         ")
    println(io, "         bind(C, name=\"$name\")")
    !isempty(imports) && println(io, "         import :: $imports")
    for a in f.args
      if a.is_string
        println(io, "         character(c_char) :: $(a.name)(*)")
      else
        emit_bind_c_arg(io, "         ", a)
      end
    end
    println(io, "         $(f.ret_ftype) :: $result_name")
    println(io, "      end function $c_name")
  end
  println(io, "   end interface")
  println(io, "")

  # Convert each string arg to C char array
  for sarg in string_arg_names
    emit_to_c_string(io, name, sarg, result_name)
  end

  c_args   = [a.is_string ? "$(a.name)_c" : a.name for a in f.args]
  c_joined = join(c_args, ", ")

  if f.is_void
    println_wrapped(io, "   call $c_name($c_joined)", " " ^ (length("   call $c_name(")))
  else
    println_wrapped(io, "   $result_name = $c_name($c_joined)", " " ^ (length("   $result_name = $c_name(")))
  end

  for sarg in string_arg_names
    println(io, "   deallocate($(sarg)_c)")
  end

  f.is_void ? println(io, "end subroutine $name") : println(io, "end function $name")
end

function gen_char_ptr_return_wrapper(io, f::FuncInfo)
  name             = f.name
  result_name      = name_to_result(name, f.ret_ftype)
  c_name           = name * "_c"
  ptr_name         = "ptr_$(result_name)_c"
  arr_name         = "$(result_name)_c"
  string_arg_names = [a.name for a in f.args if a.is_string]
  joined           = join((a.name for a in f.args), ", ")

  println(io, "")
  println(io, "!---------------------------------------------")
  println(io, "! $name")
  println(io, "!---------------------------------------------")
  # Always put result(...) on its own line for char* return wrappers
  println_wrapped(io, "function $name($joined) &", " " ^ length("function $name("))
  println(io, "   result($result_name)")

  for a in f.args
    a.is_string ? println(io, "   character(len=*) :: $(a.name)") : emit_wrapper_arg(io, a)
  end
  println(io, "   character(:), allocatable :: $result_name")
  for sarg in string_arg_names
    println(io, "   character(c_char), allocatable :: $(sarg)_c(:)")
  end
  println(io, "   type(c_ptr) :: $ptr_name")
  println(io, "   integer :: i, n")
  println(io, "   character(c_char), pointer :: $arr_name(:)")
  println(io, "")

  # Build import list for inner bind(C) interface:
  # non-string args + c_ptr (return) + c_char (if any string arg)
  inner_args = [ArgInfo(a.name, a.ftype, a.suffix, false) for a in f.args if !a.is_string]
  imports = build_import(inner_args, "type(c_ptr)", false)
  occursin("c_ptr", imports) || (imports = isempty(imports) ? "c_ptr" : "$imports, c_ptr")
  !isempty(string_arg_names) && !occursin("c_char", imports) && (imports *= ", c_char")

  println(io, "   interface")
  emit_subprogram_header(io, "      ", c_name, joined, result_name, "         ")
  println(io, "         bind(C, name=\"$name\")")
  !isempty(imports) && println(io, "         import :: $imports")
  for a in f.args
    a.is_string ? println(io, "         character(c_char) :: $(a.name)(*)") : emit_bind_c_arg(io, "         ", a)
  end
  println(io, "         type(c_ptr) :: $result_name")
  println(io, "      end function $c_name")
  println(io, "   end interface")
  println(io, "")

  # Convert string args to C
  for sarg in string_arg_names
    emit_to_c_string(io, name, sarg, result_name)
  end

  c_args   = [a.is_string ? "$(a.name)_c" : a.name for a in f.args]
  c_joined = join(c_args, ", ")
  println_wrapped(io, "   $ptr_name = $c_name($c_joined)", " " ^ (length("   $ptr_name = $c_name(")))

  # Guard against C_NULL: no allocation needed, "" auto-allocates to length 0
  println(io, "   if (.not. c_associated($ptr_name)) then")
  println(io, "      $result_name = \"\"")
  for sarg in string_arg_names
    println(io, "      deallocate($(sarg)_c)")
  end
  println(io, "      return")
  println(io, "   end if")

  # Scan length then copy
  emit_bounded_length(io, "   ", ptr_name, arr_name)
  println(io, "   allocate(character(len=n)::$result_name)")
  println(io, "   do i = 1, n")
  println(io, "      $result_name(i:i) = $arr_name(i)")
  println(io, "   end do")

  for sarg in string_arg_names
    println(io, "   deallocate($(sarg)_c)")
  end
  println(io, "end function $name")
end

# Wrapper of a function with a const char** output argument (and possibly string input arguments): the Fortran argument
# is a character(:), allocatable, intent(inout) that is assigned only if the C function wrote the string
function gen_string_output_wrapper(io, f::FuncInfo)
  name             = f.name
  joined           = join((a.name for a in f.args), ", ")
  result_name      = name_to_result(name, f.ret_ftype)
  c_name           = name * "_c"
  string_arg_names = [a.name for a in f.args if a.is_string]
  output_names     = [a.name for a in f.args if a.is_output_string]
  imports          = build_import(f.args, f.ret_ftype, f.is_void)

  println(io, "")
  println(io, "!---------------------------------------------")
  println(io, "! $name")
  println(io, "!---------------------------------------------")
  emit_subprogram_header(io, "", name, joined, result_name, "   "; with_amp=false)

  for a in f.args
    if a.is_string
      println(io, "   character(len=*) :: $(a.name)")
    elseif a.is_output_string
      println(io, "   character(:), allocatable, intent(inout) :: $(a.name)")
    else
      emit_wrapper_arg(io, a)
    end
  end
  println(io, "   $(f.ret_ftype) :: $result_name")
  for sarg in string_arg_names
    println(io, "   character(c_char), allocatable :: $(sarg)_c(:)")
  end
  for out in output_names
    println(io, "   type(c_ptr) :: ptr_$(out)_c")
  end
  println(io, "   integer :: i, n")
  for out in output_names
    println(io, "   character(c_char), pointer :: $(out)_c(:)")
  end
  println(io, "")

  println(io, "   interface")
  emit_subprogram_header(io, "      ", c_name, joined, result_name, "         ")
  println(io, "         bind(C, name=\"$name\")")
  !isempty(imports) && println(io, "         import :: $imports")
  for a in f.args
    a.is_string ? println(io, "         character(c_char) :: $(a.name)(*)") : emit_bind_c_arg(io, "         ", a)
  end
  println(io, "         $(f.ret_ftype) :: $result_name")
  println(io, "      end function $c_name")
  println(io, "   end interface")
  println(io, "")

  # Convert string args to C
  for sarg in string_arg_names
    emit_to_c_string(io, name, sarg, result_name)
  end
  for out in output_names
    println(io, "   ptr_$(out)_c = c_null_ptr")
  end

  c_args   = [a.is_string ? "$(a.name)_c" : (a.is_output_string ? "ptr_$(a.name)_c" : a.name) for a in f.args]
  c_joined = join(c_args, ", ")
  println_wrapped(io, "   $result_name = $c_name($c_joined)", " " ^ (length("   $result_name = $c_name(")))
  for sarg in string_arg_names
    println(io, "   deallocate($(sarg)_c)")
  end

  # Copy each output string if it was written
  for out in output_names
    println(io, "   ! $out is assigned only if the C function wrote it")
    println(io, "   if (c_associated(ptr_$(out)_c)) then")
    emit_bounded_length(io, "      ", "ptr_$(out)_c", "$(out)_c")
    println(io, "      if (allocated($out)) deallocate($out)")
    println(io, "      allocate(character(len=n)::$out)")
    println(io, "      do i = 1, n")
    println(io, "         $out(i:i) = $(out)_c(i)")
    println(io, "      end do")
    println(io, "   end if")
  end
  println(io, "end function $name")
end

function main_fortran()
  include_dir = joinpath(@__DIR__, "..", "..", "C")
  header_path = joinpath(include_dir, "Uno_C_API.h")

  args = get_default_args()
  push!(args, "-I$include_dir")

  ctx = create_context([header_path], args)
  tu = ctx.trans_units[1]
  root = Clang.getTranslationUnitCursor(tu)

  # Single pass — keep ctx alive via GC.@preserve
  funcs = GC.@preserve ctx tu collect_funcs(root)

  fortran_dir = joinpath(@__DIR__, "..", "..", "Fortran")

  out_c = joinpath(fortran_dir, "uno_c.f90")
  open(out_c, "w") do io
    gen_uno_c(io, include_dir, funcs)
  end
  println("Generated: $out_c")

  out_fortran = joinpath(fortran_dir, "uno_fortran.f90")
  open(out_fortran, "w") do io
    gen_uno_fortran(io, funcs)
  end
  println("Generated: $out_fortran")
end

# If we want to use the file as a script with `julia wrapper_fortran.jl`
if abspath(PROGRAM_FILE) == @__FILE__
  main_fortran()
end