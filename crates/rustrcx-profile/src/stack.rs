//! Complete physical process stack (`rustrcx.tech.v2`) for full GDSII/OASIS
//! extraction, 2.5D arbitrary-polygon PEX, 2D FVM sheet resistance, and 3D field solving.

use rustrcx_core::local::{LocalLayerModel, LocalLayerPair, LocalTech};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Process corner selector.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Corner {
    /// Low-R, low-C (best-case parasitic / fast hold corner).
    Min,
    /// Nominal / typical corner.
    #[default]
    Nom,
    /// High-R, high-C (worst-case parasitic / slow setup corner).
    Max,
}

impl Corner {
    /// Parse a corner string (`min`, `nom`, `max`).
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "min" | "lrlc" | "ff" => Some(Self::Min),
            "nom" | "typical" | "tt" => Some(Self::Nom),
            "max" | "hrhc" | "ss" => Some(Self::Max),
            _ => None,
        }
    }

    /// Canonical short name (`min`, `nom`, `max`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Min => "min",
            Self::Nom => "nom",
            Self::Max => "max",
        }
    }

    /// Corresponding Magic extract variant name.
    #[must_use]
    pub const fn magic_variant(self) -> &'static str {
        match self {
            Self::Min => "(lrlc)",
            Self::Nom => "()",
            Self::Max => "(hrhc)",
        }
    }
}

/// Supported built-in open-source PDKs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PdkKind {
    /// SkyWater 130 nm (`sky130A`).
    Sky130A,
    /// IHP 130 nm BiCMOS (`ihp-sg13g2`).
    IhpSg13g2,
    /// GlobalFoundries 180 nm MCU (`gf180mcuD`).
    Gf180McuD,
}

impl PdkKind {
    /// Parse common PDK aliases (`sky130`, `sky130A`, `ihp`, `ihp-sg13g2`, `gf180`, `gf180mcuD`).
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "sky130" | "sky130a" | "sky130_fd_sc_hd" => Some(Self::Sky130A),
            "ihp" | "ihp-sg13g2" | "ihp_sg13g2" | "sg13g2" => Some(Self::IhpSg13g2),
            "gf180" | "gf180mcu" | "gf180mcud" => Some(Self::Gf180McuD),
            _ => None,
        }
    }

    /// Canonical PDK identifier.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Sky130A => "sky130A",
            Self::IhpSg13g2 => "ihp-sg13g2",
            Self::Gf180McuD => "gf180mcuD",
        }
    }
}

/// GDSII `(layer, datatype)` pair.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct GdsLayerPair {
    pub layer: i16,
    pub datatype: i16,
}

impl GdsLayerPair {
    #[inline]
    #[must_use]
    pub const fn new(layer: i16, datatype: i16) -> Self {
        Self { layer, datatype }
    }
}

/// Role of a conductor layer in connectivity and device extraction.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ConductorKind {
    /// Substrate / well (`nwell`, `pwell`).
    Well,
    /// Active diffusion / tap (`diff`, `tap`, `Activ`, `comp`).
    Diffusion,
    /// Polysilicon gate / interconnect (`poly`, `GatPoly`, `Poly2`).
    Poly,
    /// Local interconnect or metal layer (`li1`, `met1..met5`, `Metal1..TopMetal2`).
    Metal,
    /// Dedicated MIM capacitor top plate (`capm`, `MIM`, `FuseTop`).
    MimPlate,
}

/// One planar dielectric stratum in the 3D process cross-section.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DielectricLayer {
    pub name: String,
    /// Bottom elevation above substrate `z = 0` in microns.
    pub z_bottom_um: f64,
    /// Top elevation in microns.
    pub z_top_um: f64,
    /// Relative permittivity (`eps_r`).
    pub eps_r: f64,
}

/// Physical & electrical model of one conducting layer in [`ProcessStack`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConductorLayer {
    /// Logical layer name (e.g., `"met1"`, `"Metal1"`, `"GatPoly"`).
    pub name: String,
    /// Magic canonical alias for tech-file matching (e.g., `"allm1"`).
    pub magic_alias: String,
    pub kind: ConductorKind,
    /// GDS drawing `(layer, datatype)` pairs (may include fill or pin shapes).
    pub gds_drawing: Vec<GdsLayerPair>,
    /// GDS pin-shape `(layer, datatype)` pairs.
    pub gds_pin: Vec<GdsLayerPair>,
    /// GDS text label `(layer, datatype)` pairs.
    pub gds_label: Vec<GdsLayerPair>,
    /// Optional per-layer NoRCX/noqrc exclusion marker `(layer, datatype)`.
    pub gds_noqrc: Vec<GdsLayerPair>,
    /// Elevation of conductor bottom above grounded substrate (`z = 0`), in um.
    pub z_bottom_um: f64,
    /// Vertical thickness in um.
    pub thickness_um: f64,
    /// Nominal minimum drawn wire width in um.
    pub min_width_um: f64,
    /// Sheet resistance in ohm per square.
    pub sheet_ohm_per_sq: f64,
    /// Area capacitance to substrate in `aF/um^2`.
    pub area_cap_af_per_um2: f64,
    /// Fringe/perimeter capacitance to substrate in `aF/um`.
    pub perimeter_cap_af_per_um: f64,
    /// Lateral sidewall coupling coefficient `K` in `C_sw = K / (d + offset)` (`aF`).
    pub sidewall_k_af: f64,
    /// Lateral sidewall offset in um (`d_0`).
    pub sidewall_offset_um: f64,
    /// Maximum lateral coupling halo in um.
    pub halo_um: f64,
    /// Whether this layer participates in parasitic R/C extraction (wells typically false).
    pub extract_parasitics: bool,
}

impl ConductorLayer {
    /// Top elevation `z_bottom_um + thickness_um` in microns.
    #[inline]
    #[must_use]
    pub fn z_top_um(&self) -> f64 {
        self.z_bottom_um + self.thickness_um
    }
}

/// Via or contact cut connecting `lower_layer` and `upper_layer`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ViaLayer {
    pub name: String,
    pub gds_cut: Vec<GdsLayerPair>,
    /// Index into `ProcessStack::conductors` of lower connected layer(s).
    pub lower_layers: Vec<usize>,
    /// Index into `ProcessStack::conductors` of upper connected layer.
    pub upper_layer: usize,
    pub z_bottom_um: f64,
    pub thickness_um: f64,
    /// Resistance per single cut in ohm.
    pub resistance_ohm_per_cut: f64,
    /// Nominal cut area in `um^2` (used to count equivalent parallel cuts for merged arrays).
    pub cut_area_um2: f64,
    /// Parasitic self/sidewall capacitance per cut in aF (0 when omitted).
    pub cap_af_per_cut: f64,
}

/// Inter-layer capacitive coupling model between `upper > lower` conductor indices.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct LayerPairCap {
    pub upper: usize,
    pub lower: usize,
    /// Parallel-plate overlap capacitance in `aF/um^2`.
    pub overlap_af_per_um2: f64,
    /// Fringe capacitance from upper layer edge onto lower layer plate (`aF/um`).
    pub sideoverlap_upper_af_per_um: f64,
    /// Fringe capacitance from lower layer edge onto upper layer plate (`aF/um`).
    pub sideoverlap_lower_af_per_um: f64,
    /// Diagonal coupling coefficient `K_diag` (`aF`, `C_diag = K_diag / sqrt(dx^2 + dz^2)`).
    pub diag_k_af: f64,
}

/// Junction marker and process model names in (N+/p-well, P+/n-well) order.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct JunctionRules {
    pub markers: Vec<GdsLayerPair>,
    pub models: [String; 2],
    #[serde(default)]
    pub hv_models: Option<[String; 2]>,
}

/// MOS capacitor identification by a polygon marker, a recognition label,
/// or accumulation active drawn on the separate tap layer.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct MosCapRule {
    pub marker: Option<GdsLayerPair>,
    pub label: Option<String>,
    pub tap_active: bool,
    pub in_nwell: Option<bool>,
    pub models: [String; 2],
    #[serde(default)]
    pub hv_models: Option<[String; 2]>,
    pub substrate_terminal: bool,
    /// A varactor plate is taken from adjacent active. MOS capacitors use the
    /// well tie when their geometry has no separate contacted plate.
    pub separate_plate: bool,
    #[serde(default)]
    pub varactor: bool,
}

/// BJT recognition marker, emitter seed layers (when separate from active),
/// and implant polarity. Terminals are traced through physically contacted
/// active, tap or emitter regions within the marked device.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BipolarRule {
    pub marker: GdsLayerPair,
    pub emitter: Option<GdsLayerPair>,
    #[serde(default)]
    pub emitter_active: Option<GdsLayerPair>,
    pub base: Option<GdsLayerPair>,
    pub pnp: bool,
    #[serde(default)]
    pub ring_collector: bool,
    pub model: String,
    pub substrate_terminal: bool,
}

/// Additional FEOL masks used for drawn devices and bulk topology.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ExtendedDeviceRules {
    pub pwell: Vec<GdsLayerPair>,
    pub deep_nwell: Vec<GdsLayerPair>,
    pub junction: Option<JunctionRules>,
    pub mos_caps: Vec<MosCapRule>,
    pub bipolar: Vec<BipolarRule>,
    /// IHP has unmarked N-active inside n-well when no p implant is present.
    pub unmarked_n_active: bool,
}

impl ExtendedDeviceRules {
    pub fn masks(&self) -> impl Iterator<Item = GdsLayerPair> + '_ {
        self.pwell
            .iter()
            .chain(&self.deep_nwell)
            .copied()
            .chain(self.junction.iter().flat_map(|d| d.markers.iter().copied()))
            .chain(self.mos_caps.iter().filter_map(|c| c.marker))
            .chain(self.bipolar.iter().flat_map(|b| {
                [Some(b.marker), b.emitter, b.emitter_active, b.base]
                    .into_iter()
                    .flatten()
            }))
    }
}

/// GDS marker layers used for device recognition (MOSFETs, MIM caps, resistors, exclusion).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct DeviceRecognitionRules {
    #[serde(default)]
    pub extended: ExtendedDeviceRules,
    /// N-well drawing layer(s) (distinguishes PMOS from NMOS).
    pub nwell: Vec<GdsLayerPair>,
    /// P+ implant mask (optional disambiguator for PMOS / p-tap).
    pub p_implant: Vec<GdsLayerPair>,
    /// N+ implant mask (optional disambiguator for NMOS / n-tap).
    pub n_implant: Vec<GdsLayerPair>,
    /// Thick gate oxide / HV marker layer(s).
    pub hv_marker: Vec<GdsLayerPair>,
    /// LVT marker layer(s).
    pub lvt_marker: Vec<GdsLayerPair>,
    /// HVT marker layer(s).
    pub hvt_marker: Vec<GdsLayerPair>,
    /// Poly resistor marker / salicide block layer(s).
    pub poly_res_marker: Vec<GdsLayerPair>,
    /// Global NoRCX exclusion marker layer(s) (e.g., IHP `148/0`).
    pub global_norcx: Vec<GdsLayerPair>,
    /// Active/diffusion conductor index in `ProcessStack::conductors`.
    pub diff_layer: Option<usize>,
    /// Tap diffusion conductor index (if separate from `diff`, e.g., SKY130 `65/44`).
    pub tap_layer: Option<usize>,
    /// Gate poly conductor index.
    pub poly_layer: Option<usize>,
    /// MIM cap top plate conductor index and bottom plate conductor index.
    pub mim_cap: Option<(usize, usize, String, f64)>,
    /// SPICE model names for LV/HV NMOS and PMOS.
    pub nmos_lv_model: String,
    pub pmos_lv_model: String,
    pub nmos_hv_model: String,
    pub pmos_hv_model: String,
    pub poly_res_model: String,
    pub poly_res_ohm_per_sq: f64,
}

/// Complete physical and electrical technology stack for a PDK and corner.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProcessStack {
    pub schema: String,
    pub pdk: String,
    pub corner: Corner,
    /// Default database units per micron (usually 1000.0 for 1 nm DBU).
    pub dbu_per_um: f64,
    /// Stratified dielectric profile from substrate (`z = 0`) up into air.
    pub dielectrics: Vec<DielectricLayer>,
    /// Conductor layers ordered strictly bottom-to-top.
    pub conductors: Vec<ConductorLayer>,
    /// Via / contact cut layers joining conductors.
    pub vias: Vec<ViaLayer>,
    /// Pairwise inter-layer overlap / sideoverlap / diagonal models.
    pub pairs: Vec<LayerPairCap>,
    /// Device & exclusion marker recognition rules.
    pub devices: DeviceRecognitionRules,
    /// Optional substrate net name (default `"VSS"` or `"SUB"`).
    pub default_substrate_net: String,
}

impl ProcessStack {
    /// Lookup relative permittivity `eps_r` at vertical coordinate `z_um`.
    #[must_use]
    pub fn eps_r_at(&self, z_um: f64) -> f64 {
        for d in &self.dielectrics {
            if z_um >= d.z_bottom_um && z_um < d.z_top_um {
                return d.eps_r;
            }
        }
        self.dielectrics.last().map_or(1.0, |d| d.eps_r)
    }

    /// Lookup pairwise coupling model for `(upper, lower)` conductor indices.
    #[must_use]
    pub fn pair(&self, upper: usize, lower: usize) -> Option<&LayerPairCap> {
        self.pairs
            .iter()
            .find(|p| p.upper == upper && p.lower == lower)
    }

    /// Build a fast `(upper, lower) -> LayerPairCap` lookup table.
    #[must_use]
    pub fn pair_table(&self) -> BTreeMap<(usize, usize), LayerPairCap> {
        self.pairs
            .iter()
            .map(|&p| ((p.upper, p.lower), p))
            .collect()
    }

    /// Convert to [`LocalTech`] for fast interactive region inspection in `RustLayout`.
    #[must_use]
    pub fn to_local_tech(&self, dbu_per_um: f64) -> LocalTech {
        let layers = self
            .conductors
            .iter()
            .map(|c| LocalLayerModel {
                name: c.name.clone(),
                sheet_ohm_per_sq: c.sheet_ohm_per_sq,
                area_cap_af_per_um2: c.area_cap_af_per_um2,
                perimeter_cap_af_per_um: c.perimeter_cap_af_per_um,
                sidewall_k_af: c.sidewall_k_af,
                sidewall_offset_um: c.sidewall_offset_um,
                halo_um: c.halo_um,
            })
            .collect();
        let pairs = self
            .pairs
            .iter()
            .map(|p| LocalLayerPair {
                upper: p.upper as u32,
                lower: p.lower as u32,
                overlap_af_per_um2: p.overlap_af_per_um2,
                sideoverlap_upper_af_per_um: p.sideoverlap_upper_af_per_um,
                sideoverlap_lower_af_per_um: p.sideoverlap_lower_af_per_um,
            })
            .collect();
        LocalTech {
            dbu_per_um,
            layers,
            pairs,
        }
    }

    /// Map a GDS `(layer, datatype)` pair to matching conductor drawing indices.
    #[must_use]
    pub fn conductor_for_drawing(&self, gds: GdsLayerPair) -> Option<usize> {
        self.conductors
            .iter()
            .position(|c| c.gds_drawing.contains(&gds))
    }

    /// Map a GDS `(layer, datatype)` pair to matching conductor label/pin index.
    #[must_use]
    pub fn conductor_for_label(&self, gds: GdsLayerPair) -> Option<usize> {
        self.conductors.iter().position(|c| {
            c.gds_label.contains(&gds) || c.gds_pin.contains(&gds) || c.gds_drawing.contains(&gds)
        })
    }

    /// Map a GDS `(layer, datatype)` pair to matching via cut index.
    #[must_use]
    pub fn via_for_cut(&self, gds: GdsLayerPair) -> Option<usize> {
        self.vias.iter().position(|v| v.gds_cut.contains(&gds))
    }

    /// Lookup conductor index by case-insensitive layer name.
    #[must_use]
    pub fn conductor_by_name(&self, name: &str) -> Option<usize> {
        self.conductors
            .iter()
            .position(|c| c.name.eq_ignore_ascii_case(name))
    }
}
