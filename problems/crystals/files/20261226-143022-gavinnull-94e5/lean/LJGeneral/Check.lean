import LJCeiling.Analytic
import LJGeneral.Compose

/-! Control: the restricted theorem `LJC.weak_duality` (parallel development) has exactly the
same statement as `LJG.weak_duality_restricted`, which is derived here from the general one. -/

example : (type_of% @LJC.weak_duality) = (type_of% @LJG.weak_duality_restricted) := rfl
