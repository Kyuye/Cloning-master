//! Formally verified molecular cloning simulator and primer design engine.
//! Mirrors `lean/CloningSpec/` (16 Lean 4 modules, 0 `sorry`) in zero-dependency Rust.

#![forbid(unsafe_code)]

pub mod base;
pub mod designer;
pub mod enzymes;
pub mod fileio;
pub mod json;
pub mod profiles;
pub mod protocol;
pub mod recommender;
pub mod specificity;
pub mod thermo;
pub mod translation;
pub mod verifier;
