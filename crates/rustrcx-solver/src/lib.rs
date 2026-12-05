//! Native pure-Rust 3D electrostatic field solvers (`fd3d`, `bem3d`), hybrid
//! 2.5D/3D refinement, TICER/floating RC reduction, and frequency-domain
//! $Y(j\omega)$ admittance verification.

pub mod admittance;
pub mod bem3d;
pub mod def_calibration;
pub mod fd3d;
pub mod hybrid;
pub mod reduce;

pub use admittance::{AdmittanceCheckReport, FrequencyCheckPoint, verify_admittance_sweep};
pub use bem3d::{Bem3dConfig, solve_cap_matrix_3d_bem};
pub use def_calibration::{
    DefCalibration, DefCalibrationConfig, calibrate_def_tech, def_corner_dielectrics,
};
pub use fd3d::{CapMatrix3d, ConductorBox3d, EPS0_AF_PER_UM, Fd3dConfig, solve_cap_matrix_3d_fd};
pub use hybrid::{SolverEngine, layout_to_3d_boxes, refine_with_3d_solver};
pub use reduce::{ReduceMode, ReduceStats, reduce_rc_network};
