import Lake
open Lake DSL

package ym2d_all_coupling_lsi where
  leanOptions := #[
    ⟨`autoImplicit, false⟩
  ]

@[default_target]
lean_lib YM2DAllCouplingLSI where
  roots := #[`YM2DAllCouplingLSI]

lean_lib AuditAxioms where
  roots := #[`AuditAxioms]
