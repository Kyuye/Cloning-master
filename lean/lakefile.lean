import Lake
open Lake DSL

package «cloning-spec» where
  leanOptions := #[
    ⟨`autoImplicit, false⟩
  ]

@[default_target]
lean_lib CloningSpec where
