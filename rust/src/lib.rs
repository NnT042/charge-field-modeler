use godot::prelude::*;

pub mod atom_core;
pub mod atom_scenarios;
pub mod calibration;
mod calibration_view;
pub mod charge_flow;
pub mod contact_shape;
#[cfg(feature = "gpu")]
pub mod gpu;
mod atom_sim;
mod field_sim;
mod focus_particle;
pub mod gyro;
pub mod hitbox;
pub mod maze;
mod path_trace;
pub mod recycling;
pub mod rough_sphere;
pub mod baryon_shells;
mod spin_stack;
mod types;
mod units;

struct ChargeFieldModelerExtension;

#[gdextension]
unsafe impl ExtensionLibrary for ChargeFieldModelerExtension {}
