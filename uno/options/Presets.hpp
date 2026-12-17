// Copyright (c) 2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_PRESETS_H
#define UNO_PRESETS_H

#include <string>

namespace uno {
   // forward declarations
   class Model;
   class Options;

   enum class Preset {
      FILTERSQP = 0,
      IPOPT,
      FUNNELSQP,
      FILTERSLP,
   };

   class Presets {
   public:
      static Preset from_string(const std::string& preset);
      static void set(Options& options, const std::string& preset);
      // sets the options of the preset in "options". The "auto" preset is picked depending on the model and on the
      // subproblem solvers available with the user options (e.g. the HSL solvers of libhsl_path)
      static void set(const Model& model, Options& options, const std::string& preset, const Options& user_options);

   protected:
      [[nodiscard]] static Preset pick_auto_preset(const Model& model, const Options& user_options);
      static void set(Options& options, Preset preset);
   };
} // namespace

#endif // UNO_PRESETS_H
