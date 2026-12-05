//! PDK process stack, OpenRCX calibration table, Magic tech, and Tech LEF
//! parsing and RC profile construction for `RustRCX`.

pub mod error;
pub mod lef;
pub mod magic_tech;
pub mod openrcx_rules;
pub mod presets;
pub mod rc_profile;
pub mod stack;

pub use error::{ProfileError, Result};
pub use magic_tech::{MagicExtractRules, parse_magic_extract};
pub use openrcx_rules::{OpenRcxRules, parse_openrcx_rules};
pub use presets::{apply_magic_rules, builtin_stack};
pub use rc_profile::{RC_PROFILE_SCHEMA, RcProfile};
pub use stack::{
    BipolarRule, ConductorKind, ConductorLayer, Corner, DeviceRecognitionRules, DielectricLayer,
    ExtendedDeviceRules, GdsLayerPair, JunctionRules, LayerPairCap, MosCapRule, PdkKind,
    ProcessStack, ViaLayer,
};
