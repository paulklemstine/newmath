import Mathlib

theorem solution (K : Type*) [Field K] [NumberField K] :
    Filter.Tendsto (fun s : ℝ => ((s : ℂ) - 1) * NumberField.dedekindZeta K s) (nhdsWithin 1 (Set.Ioi 1))
      (nhds ((((2 : ℝ) ^ NumberField.InfinitePlace.nrRealPlaces K * (2 * Real.pi) ^ NumberField.InfinitePlace.nrComplexPlaces K *
          NumberField.Units.regulator K * NumberField.classNumber K) /
        (NumberField.Units.torsionOrder K * Real.sqrt |(NumberField.discr K : ℝ)|) : ℝ) : ℂ)) :=
  NumberField.tendsto_sub_one_mul_dedekindZeta_nhdsGT K
