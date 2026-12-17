import Lake
open Lake DSL

require "leanprover-community" / "mathlib" @ git "v4.29.1"

package «ObserverPatchHolography» where
  leanOptions := #[
    ⟨`autoImplicit, false⟩,
    ⟨`relaxedAutoImplicit, false⟩,
    ⟨`pp.unicode.fun, true⟩
  ]

-- One library per folder. Each builds every module in its folder.
@[default_target]
lean_lib «Computation» where
  globs := #[.submodules `Computation]

@[default_target]
lean_lib «Dynamics» where
  globs := #[.submodules `Dynamics]

@[default_target]
lean_lib «EventAlgebra» where
  globs := #[.submodules `EventAlgebra]

@[default_target]
lean_lib «Geometry» where
  globs := #[.submodules `Geometry]

@[default_target]
lean_lib «InformationProjection» where
  globs := #[.submodules `InformationProjection]

@[default_target]
lean_lib «ObservableNormalForms» where
  globs := #[.submodules `ObservableNormalForms]

@[default_target]
lean_lib «ObserverPatchHolography» where
  globs := #[.submodules `ObserverPatchHolography]

@[default_target]
lean_lib «QFT» where
  globs := #[.submodules `QFT]

@[default_target]
lean_lib «Screen» where
  globs := #[.submodules `Screen]

@[default_target]
lean_lib «Thermodynamics» where
  globs := #[.submodules `Thermodynamics]

@[default_target]
lean_lib «Time» where
  globs := #[.submodules `Time]

@[default_target]
lean_lib «Tower» where
  globs := #[.submodules `Tower]

@[default_target]
lean_lib «Variational» where
  globs := #[.submodules `Variational]
