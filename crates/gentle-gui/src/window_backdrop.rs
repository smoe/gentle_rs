//! Window backdrop configuration and rendering helpers.

use egui::{self, Color32, Rect, Ui, Vec2};
use serde::{Deserialize, Serialize};
use std::{
    collections::{HashMap, HashSet},
    env,
    path::PathBuf,
    sync::{OnceLock, RwLock},
};

const DEFAULT_BACKDROP_MANIFEST: &str =
    include_str!("../../../assets/backgrounds/window_backdrops.tsv");
const PREVIOUS_MAIN_IMAGE_PATH: &str = "assets/backgrounds/Rostock_Neuer_Markt.jpeg";
const DEFAULT_MAIN_IMAGE_PATH: &str = "assets/backgrounds/BMFZ_atrium_exterior_at_night.jpg";
const PREVIOUS_SEQUENCE_IMAGE_PATH: &str = "assets/backgrounds/Lab_PCR_Machines.jpg";
const PREVIOUS_POOL_IMAGE_PATH: &str = "assets/backgrounds/Lab_Plates_Piles.jpg";
const PREVIOUS_CONFIGURATION_IMAGE_PATH: &str = "assets/backgrounds/Lab_Glas_Dry.jpg";
const DEFAULT_SEQUENCE_IMAGE_PATH: &str = "assets/backgrounds/L3003_colourful_workbench.jpg";
const DEFAULT_SPLICING_IMAGE_PATH: &str = "assets/backgrounds/Lab_Hood.jpg";
const DEFAULT_POOL_IMAGE_PATH: &str = "assets/backgrounds/L3003_colourful_racks.jpg";
const DEFAULT_CONFIGURATION_IMAGE_PATH: &str = "assets/backgrounds/L3003_extraction_arms.jpg";
const DEFAULT_HELP_IMAGE_PATH: &str = "assets/backgrounds/iegt-atrium-interior-at-night.jpg";
const DEFAULT_AGENT_ASSISTANT_IMAGE_PATH: &str = "assets/backgrounds/AI_AgentInterface.png";
const DEFAULT_SYNTHETIC_BIOLOGY_IMAGE_PATH: &str = "assets/backgrounds/Synthetic_Biology.png";
const DEFAULT_PCR_DESIGNER_IMAGE_PATH: &str = "assets/backgrounds/PCR_Designer.png";

const DEFAULT_MAIN_TINT_RGB: [u8; 3] = [158, 108, 66];
const DEFAULT_SEQUENCE_TINT_RGB: [u8; 3] = [176, 116, 72];
const DEFAULT_SPLICING_TINT_RGB: [u8; 3] = [113, 135, 86];
const DEFAULT_POOL_TINT_RGB: [u8; 3] = [148, 95, 58];
const DEFAULT_CONFIGURATION_TINT_RGB: [u8; 3] = [169, 118, 79];
const DEFAULT_HELP_TINT_RGB: [u8; 3] = [141, 92, 56];
const DEFAULT_AGENT_ASSISTANT_TINT_RGB: [u8; 3] = [158, 122, 83];
const DEFAULT_SYNTHETIC_BIOLOGY_TINT_RGB: [u8; 3] = [72, 132, 91];
const DEFAULT_PCR_DESIGNER_TINT_RGB: [u8; 3] = [78, 124, 137];
const DEFAULT_MAIN_GRADIENT_END_RGB: [u8; 3] = [230, 190, 132];
const DEFAULT_SEQUENCE_GRADIENT_END_RGB: [u8; 3] = [238, 201, 145];
const DEFAULT_SPLICING_GRADIENT_END_RGB: [u8; 3] = [181, 203, 151];
const DEFAULT_POOL_GRADIENT_END_RGB: [u8; 3] = [224, 172, 119];
const DEFAULT_CONFIGURATION_GRADIENT_END_RGB: [u8; 3] = [231, 195, 153];
const DEFAULT_HELP_GRADIENT_END_RGB: [u8; 3] = [216, 174, 127];
const DEFAULT_AGENT_ASSISTANT_GRADIENT_END_RGB: [u8; 3] = [224, 196, 146];
const DEFAULT_SYNTHETIC_BIOLOGY_GRADIENT_END_RGB: [u8; 3] = [151, 207, 142];
const DEFAULT_PCR_DESIGNER_GRADIENT_END_RGB: [u8; 3] = [229, 193, 139];
const MISSING_IMAGE_GRADIENT_START_RGB: [u8; 3] = [94, 105, 107];
const MISSING_IMAGE_GRADIENT_END_RGB: [u8; 3] = [190, 178, 160];
const MISSING_IMAGE_GRADIENT_OPACITY: f32 = 0.30;
const BACKDROP_TEXTURE_HINT_PX: f32 = 1024.0;
const BACKDROP_IMAGE_TINT_RGB: [u8; 3] = [255, 252, 214];
const BACKDROP_TINT_BRIGHTEN_GAMMA: f32 = 1.18;
const BACKDROP_IMAGE_OPACITY_SCALE: f32 = 0.50;
const BACKDROP_TINT_OPACITY_SCALE: f32 = 0.42;
const BACKDROP_WARM_ACCENT_BLEND: f32 = 0.28;
const BACKDROP_WARM_ACCENT_RGB: [u8; 3] = [255, 230, 156];
const BACKDROP_BASE_FILL_RGB: [u8; 3] = [247, 243, 232];
const BACKDROP_BASE_ACCENT_BLEND: f32 = 0.10;
const BACKDROP_CONTENT_VEIL_RGB: [u8; 3] = [251, 249, 242];
const BACKDROP_OVERDRAW_PX: f32 = 2.0;
pub const WINDOW_CONTENT_INSET_PX: f32 = 8.0;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WindowBackdropPreset {
    pub window_id: String,
    pub image_path: String,
    pub title: String,
    pub location: String,
}

fn manifest_presets_from(manifest: &str) -> Vec<WindowBackdropPreset> {
    manifest
        .lines()
        .filter(|line| !line.trim().is_empty() && !line.trim_start().starts_with('#'))
        .skip_while(|line| line.starts_with("window_id\t"))
        .filter_map(|line| {
            let mut fields = line.split('\t');
            let window_id = fields.next()?.trim();
            let image_path = fields.next()?.trim();
            let title = fields.next()?.trim();
            let location = fields.next().unwrap_or_default().trim();
            (!window_id.is_empty() && !image_path.is_empty() && !title.is_empty()).then(|| {
                WindowBackdropPreset {
                    window_id: window_id.to_string(),
                    image_path: image_path.to_string(),
                    title: title.to_string(),
                    location: location.to_string(),
                }
            })
        })
        .collect()
}

pub fn bundled_window_backdrop_presets() -> &'static [WindowBackdropPreset] {
    static PRESETS: OnceLock<Vec<WindowBackdropPreset>> = OnceLock::new();
    PRESETS.get_or_init(|| manifest_presets_from(DEFAULT_BACKDROP_MANIFEST))
}

fn manifest_image_path_from(manifest: &str, window_id: &str, fallback: &str) -> String {
    manifest
        .lines()
        .filter(|line| !line.trim().is_empty() && !line.trim_start().starts_with('#'))
        .skip_while(|line| line.starts_with("window_id\t"))
        .filter_map(|line| {
            let mut fields = line.split('\t');
            Some((fields.next()?.trim(), fields.next()?.trim()))
        })
        .find_map(|(id, path)| (id == window_id && !path.is_empty()).then(|| path.to_string()))
        .unwrap_or_else(|| fallback.to_string())
}

fn manifest_image_path(window_id: &str, fallback: &str) -> String {
    manifest_image_path_from(DEFAULT_BACKDROP_MANIFEST, window_id, fallback)
}

fn default_main_image_path() -> String {
    manifest_image_path("main", DEFAULT_MAIN_IMAGE_PATH)
}

fn default_sequence_image_path() -> String {
    manifest_image_path("sequence", DEFAULT_SEQUENCE_IMAGE_PATH)
}

fn default_splicing_image_path() -> String {
    manifest_image_path("splicing", DEFAULT_SPLICING_IMAGE_PATH)
}

fn default_pool_image_path() -> String {
    manifest_image_path("pool", DEFAULT_POOL_IMAGE_PATH)
}

fn default_configuration_image_path() -> String {
    manifest_image_path("configuration", DEFAULT_CONFIGURATION_IMAGE_PATH)
}

fn default_help_image_path() -> String {
    manifest_image_path("help", DEFAULT_HELP_IMAGE_PATH)
}

fn default_agent_assistant_image_path() -> String {
    manifest_image_path("agent_assistant", DEFAULT_AGENT_ASSISTANT_IMAGE_PATH)
}

fn default_synthetic_biology_image_path() -> String {
    manifest_image_path("synthetic_biology", DEFAULT_SYNTHETIC_BIOLOGY_IMAGE_PATH)
}

fn default_pcr_designer_image_path() -> String {
    manifest_image_path("pcr_designer", DEFAULT_PCR_DESIGNER_IMAGE_PATH)
}

fn default_main_tint_rgb() -> [u8; 3] {
    DEFAULT_MAIN_TINT_RGB
}

fn default_sequence_tint_rgb() -> [u8; 3] {
    DEFAULT_SEQUENCE_TINT_RGB
}

fn default_splicing_tint_rgb() -> [u8; 3] {
    DEFAULT_SPLICING_TINT_RGB
}

fn default_pool_tint_rgb() -> [u8; 3] {
    DEFAULT_POOL_TINT_RGB
}

fn default_configuration_tint_rgb() -> [u8; 3] {
    DEFAULT_CONFIGURATION_TINT_RGB
}

fn default_help_tint_rgb() -> [u8; 3] {
    DEFAULT_HELP_TINT_RGB
}

fn default_agent_assistant_tint_rgb() -> [u8; 3] {
    DEFAULT_AGENT_ASSISTANT_TINT_RGB
}

fn default_synthetic_biology_tint_rgb() -> [u8; 3] {
    DEFAULT_SYNTHETIC_BIOLOGY_TINT_RGB
}

fn default_pcr_designer_tint_rgb() -> [u8; 3] {
    DEFAULT_PCR_DESIGNER_TINT_RGB
}

macro_rules! gradient_end_default {
    ($name:ident, $value:ident) => {
        fn $name() -> [u8; 3] {
            $value
        }
    };
}

gradient_end_default!(default_main_gradient_end_rgb, DEFAULT_MAIN_GRADIENT_END_RGB);
gradient_end_default!(
    default_sequence_gradient_end_rgb,
    DEFAULT_SEQUENCE_GRADIENT_END_RGB
);
gradient_end_default!(
    default_splicing_gradient_end_rgb,
    DEFAULT_SPLICING_GRADIENT_END_RGB
);
gradient_end_default!(default_pool_gradient_end_rgb, DEFAULT_POOL_GRADIENT_END_RGB);
gradient_end_default!(
    default_configuration_gradient_end_rgb,
    DEFAULT_CONFIGURATION_GRADIENT_END_RGB
);
gradient_end_default!(default_help_gradient_end_rgb, DEFAULT_HELP_GRADIENT_END_RGB);
gradient_end_default!(
    default_agent_assistant_gradient_end_rgb,
    DEFAULT_AGENT_ASSISTANT_GRADIENT_END_RGB
);
gradient_end_default!(
    default_synthetic_biology_gradient_end_rgb,
    DEFAULT_SYNTHETIC_BIOLOGY_GRADIENT_END_RGB
);
gradient_end_default!(
    default_pcr_designer_gradient_end_rgb,
    DEFAULT_PCR_DESIGNER_GRADIENT_END_RGB
);

pub fn default_tint_rgb_for_kind(kind: WindowBackdropKind) -> [u8; 3] {
    match kind {
        WindowBackdropKind::Main => DEFAULT_MAIN_TINT_RGB,
        WindowBackdropKind::Sequence => DEFAULT_SEQUENCE_TINT_RGB,
        WindowBackdropKind::Splicing => DEFAULT_SPLICING_TINT_RGB,
        WindowBackdropKind::Pool => DEFAULT_POOL_TINT_RGB,
        WindowBackdropKind::Configuration => DEFAULT_CONFIGURATION_TINT_RGB,
        WindowBackdropKind::Help => DEFAULT_HELP_TINT_RGB,
        WindowBackdropKind::AgentAssistant => DEFAULT_AGENT_ASSISTANT_TINT_RGB,
        WindowBackdropKind::SyntheticBiology => DEFAULT_SYNTHETIC_BIOLOGY_TINT_RGB,
        WindowBackdropKind::PcrDesigner => DEFAULT_PCR_DESIGNER_TINT_RGB,
    }
}

fn sanitize_opacity(value: f32, default: f32) -> f32 {
    if value.is_finite() {
        value.clamp(0.0, 0.25)
    } else {
        default
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WindowBackdropKind {
    Main,
    Sequence,
    Splicing,
    Pool,
    Configuration,
    Help,
    AgentAssistant,
    SyntheticBiology,
    PcrDesigner,
}

impl WindowBackdropKind {
    fn label(self) -> &'static str {
        match self {
            Self::Main => "GENtle",
            Self::Sequence => "DNA",
            Self::Splicing => "SPLICING",
            Self::Pool => "POOL",
            Self::Configuration => "SETTINGS",
            Self::Help => "HELP",
            Self::AgentAssistant => "AGENT",
            Self::SyntheticBiology => "SYNTHETIC BIOLOGY",
            Self::PcrDesigner => "PCR DESIGNER",
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct WindowBackdropSettings {
    pub enabled: bool,
    pub draw_images: bool,
    pub tint_opacity: f32,
    pub image_opacity: f32,
    pub show_text_watermark: bool,
    #[serde(default = "default_main_image_path")]
    pub main_image_path: String,
    #[serde(default = "default_sequence_image_path")]
    pub sequence_image_path: String,
    #[serde(default = "default_splicing_image_path")]
    pub splicing_image_path: String,
    #[serde(default = "default_pool_image_path")]
    pub pool_image_path: String,
    #[serde(default = "default_configuration_image_path")]
    pub configuration_image_path: String,
    #[serde(default = "default_help_image_path")]
    pub help_image_path: String,
    #[serde(default = "default_agent_assistant_image_path")]
    pub agent_assistant_image_path: String,
    #[serde(default = "default_synthetic_biology_image_path")]
    pub synthetic_biology_image_path: String,
    #[serde(default = "default_pcr_designer_image_path")]
    pub pcr_designer_image_path: String,
    #[serde(default = "default_main_tint_rgb")]
    pub main_tint_rgb: [u8; 3],
    #[serde(default = "default_sequence_tint_rgb")]
    pub sequence_tint_rgb: [u8; 3],
    #[serde(default = "default_splicing_tint_rgb")]
    pub splicing_tint_rgb: [u8; 3],
    #[serde(default = "default_pool_tint_rgb")]
    pub pool_tint_rgb: [u8; 3],
    #[serde(default = "default_configuration_tint_rgb")]
    pub configuration_tint_rgb: [u8; 3],
    #[serde(default = "default_help_tint_rgb")]
    pub help_tint_rgb: [u8; 3],
    #[serde(default = "default_agent_assistant_tint_rgb")]
    pub agent_assistant_tint_rgb: [u8; 3],
    #[serde(default = "default_synthetic_biology_tint_rgb")]
    pub synthetic_biology_tint_rgb: [u8; 3],
    #[serde(default = "default_pcr_designer_tint_rgb")]
    pub pcr_designer_tint_rgb: [u8; 3],
    #[serde(default = "default_main_gradient_end_rgb")]
    pub main_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_sequence_gradient_end_rgb")]
    pub sequence_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_splicing_gradient_end_rgb")]
    pub splicing_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_pool_gradient_end_rgb")]
    pub pool_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_configuration_gradient_end_rgb")]
    pub configuration_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_help_gradient_end_rgb")]
    pub help_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_agent_assistant_gradient_end_rgb")]
    pub agent_assistant_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_synthetic_biology_gradient_end_rgb")]
    pub synthetic_biology_gradient_end_rgb: [u8; 3],
    #[serde(default = "default_pcr_designer_gradient_end_rgb")]
    pub pcr_designer_gradient_end_rgb: [u8; 3],
}

impl Default for WindowBackdropSettings {
    fn default() -> Self {
        Self {
            enabled: true,
            draw_images: true,
            tint_opacity: 0.16,
            image_opacity: 0.22,
            show_text_watermark: false,
            main_image_path: default_main_image_path(),
            sequence_image_path: default_sequence_image_path(),
            splicing_image_path: default_splicing_image_path(),
            pool_image_path: default_pool_image_path(),
            configuration_image_path: default_configuration_image_path(),
            help_image_path: default_help_image_path(),
            agent_assistant_image_path: default_agent_assistant_image_path(),
            synthetic_biology_image_path: default_synthetic_biology_image_path(),
            pcr_designer_image_path: default_pcr_designer_image_path(),
            main_tint_rgb: default_main_tint_rgb(),
            sequence_tint_rgb: default_sequence_tint_rgb(),
            splicing_tint_rgb: default_splicing_tint_rgb(),
            pool_tint_rgb: default_pool_tint_rgb(),
            configuration_tint_rgb: default_configuration_tint_rgb(),
            help_tint_rgb: default_help_tint_rgb(),
            agent_assistant_tint_rgb: default_agent_assistant_tint_rgb(),
            synthetic_biology_tint_rgb: default_synthetic_biology_tint_rgb(),
            pcr_designer_tint_rgb: default_pcr_designer_tint_rgb(),
            main_gradient_end_rgb: default_main_gradient_end_rgb(),
            sequence_gradient_end_rgb: default_sequence_gradient_end_rgb(),
            splicing_gradient_end_rgb: default_splicing_gradient_end_rgb(),
            pool_gradient_end_rgb: default_pool_gradient_end_rgb(),
            configuration_gradient_end_rgb: default_configuration_gradient_end_rgb(),
            help_gradient_end_rgb: default_help_gradient_end_rgb(),
            agent_assistant_gradient_end_rgb: default_agent_assistant_gradient_end_rgb(),
            synthetic_biology_gradient_end_rgb: default_synthetic_biology_gradient_end_rgb(),
            pcr_designer_gradient_end_rgb: default_pcr_designer_gradient_end_rgb(),
        }
    }
}

impl WindowBackdropSettings {
    pub fn image_path_for_kind(&self, kind: WindowBackdropKind) -> &str {
        match kind {
            WindowBackdropKind::Main => self.main_image_path.as_str(),
            WindowBackdropKind::Sequence => self.sequence_image_path.as_str(),
            WindowBackdropKind::Splicing => self.splicing_image_path.as_str(),
            WindowBackdropKind::Pool => self.pool_image_path.as_str(),
            WindowBackdropKind::Configuration => self.configuration_image_path.as_str(),
            WindowBackdropKind::Help => self.help_image_path.as_str(),
            WindowBackdropKind::AgentAssistant => self.agent_assistant_image_path.as_str(),
            WindowBackdropKind::SyntheticBiology => self.synthetic_biology_image_path.as_str(),
            WindowBackdropKind::PcrDesigner => self.pcr_designer_image_path.as_str(),
        }
    }

    pub fn tint_color_for_kind(&self, kind: WindowBackdropKind) -> Color32 {
        let [r, g, b] = match kind {
            WindowBackdropKind::Main => self.main_tint_rgb,
            WindowBackdropKind::Sequence => self.sequence_tint_rgb,
            WindowBackdropKind::Splicing => self.splicing_tint_rgb,
            WindowBackdropKind::Pool => self.pool_tint_rgb,
            WindowBackdropKind::Configuration => self.configuration_tint_rgb,
            WindowBackdropKind::Help => self.help_tint_rgb,
            WindowBackdropKind::AgentAssistant => self.agent_assistant_tint_rgb,
            WindowBackdropKind::SyntheticBiology => self.synthetic_biology_tint_rgb,
            WindowBackdropKind::PcrDesigner => self.pcr_designer_tint_rgb,
        };
        Color32::from_rgb(r, g, b)
    }

    pub fn gradient_colors_for_kind(&self, kind: WindowBackdropKind) -> (Color32, Color32) {
        let start = self.tint_color_for_kind(kind);
        let [r, g, b] = match kind {
            WindowBackdropKind::Main => self.main_gradient_end_rgb,
            WindowBackdropKind::Sequence => self.sequence_gradient_end_rgb,
            WindowBackdropKind::Splicing => self.splicing_gradient_end_rgb,
            WindowBackdropKind::Pool => self.pool_gradient_end_rgb,
            WindowBackdropKind::Configuration => self.configuration_gradient_end_rgb,
            WindowBackdropKind::Help => self.help_gradient_end_rgb,
            WindowBackdropKind::AgentAssistant => self.agent_assistant_gradient_end_rgb,
            WindowBackdropKind::SyntheticBiology => self.synthetic_biology_gradient_end_rgb,
            WindowBackdropKind::PcrDesigner => self.pcr_designer_gradient_end_rgb,
        };
        (start, Color32::from_rgb(r, g, b))
    }

    pub fn apply_runtime_defaults_if_legacy(&mut self) {
        self.main_image_path = migrate_builtin_default_path(
            &self.main_image_path,
            PREVIOUS_MAIN_IMAGE_PATH,
            DEFAULT_MAIN_IMAGE_PATH,
        );
        self.sequence_image_path = migrate_builtin_default_path(
            &self.sequence_image_path,
            PREVIOUS_SEQUENCE_IMAGE_PATH,
            DEFAULT_SEQUENCE_IMAGE_PATH,
        );
        self.pool_image_path = migrate_builtin_default_path(
            &self.pool_image_path,
            PREVIOUS_POOL_IMAGE_PATH,
            DEFAULT_POOL_IMAGE_PATH,
        );
        self.configuration_image_path = migrate_builtin_default_path(
            &self.configuration_image_path,
            PREVIOUS_CONFIGURATION_IMAGE_PATH,
            DEFAULT_CONFIGURATION_IMAGE_PATH,
        );
        self.main_image_path = migrate_legacy_image_path(&self.main_image_path);
        self.sequence_image_path = migrate_legacy_image_path(&self.sequence_image_path);
        self.splicing_image_path = migrate_legacy_image_path(&self.splicing_image_path);
        self.pool_image_path = migrate_legacy_image_path(&self.pool_image_path);
        self.configuration_image_path = migrate_legacy_image_path(&self.configuration_image_path);
        self.help_image_path = migrate_legacy_image_path(&self.help_image_path);
        self.agent_assistant_image_path =
            migrate_legacy_image_path(&self.agent_assistant_image_path);
        self.synthetic_biology_image_path =
            migrate_legacy_image_path(&self.synthetic_biology_image_path);
        self.pcr_designer_image_path = migrate_legacy_image_path(&self.pcr_designer_image_path);

        self.tint_opacity = sanitize_opacity(self.tint_opacity, 0.16);
        self.image_opacity = sanitize_opacity(self.image_opacity, 0.22);

        let legacy_rows_empty = self.main_image_path.trim().is_empty()
            && self.sequence_image_path.trim().is_empty()
            && self.pool_image_path.trim().is_empty()
            && self.configuration_image_path.trim().is_empty()
            && self.help_image_path.trim().is_empty();
        if legacy_rows_empty {
            self.main_image_path = default_main_image_path();
            self.sequence_image_path = default_sequence_image_path();
            if self.splicing_image_path.trim().is_empty() {
                self.splicing_image_path = default_splicing_image_path();
            }
            self.pool_image_path = default_pool_image_path();
            self.configuration_image_path = default_configuration_image_path();
            self.help_image_path = default_help_image_path();
            self.agent_assistant_image_path = default_agent_assistant_image_path();
            self.synthetic_biology_image_path = default_synthetic_biology_image_path();
        }

        if legacy_rows_empty && !self.enabled {
            self.enabled = true;
        }
    }
}

static ACTIVE_SETTINGS: OnceLock<RwLock<WindowBackdropSettings>> = OnceLock::new();
static RESOLVED_URI_CACHE: OnceLock<RwLock<HashMap<String, Option<String>>>> = OnceLock::new();
static PREWARMED_URI_SET: OnceLock<RwLock<HashSet<String>>> = OnceLock::new();

fn active_settings() -> &'static RwLock<WindowBackdropSettings> {
    ACTIVE_SETTINGS.get_or_init(|| RwLock::new(WindowBackdropSettings::default()))
}

fn resolved_uri_cache() -> &'static RwLock<HashMap<String, Option<String>>> {
    RESOLVED_URI_CACHE.get_or_init(|| RwLock::new(HashMap::new()))
}

fn prewarmed_uri_set() -> &'static RwLock<HashSet<String>> {
    PREWARMED_URI_SET.get_or_init(|| RwLock::new(HashSet::new()))
}

fn clear_runtime_caches() {
    if let Ok(mut cache) = resolved_uri_cache().write() {
        cache.clear();
    }
    if let Ok(mut warmed) = prewarmed_uri_set().write() {
        warmed.clear();
    }
}

pub fn current_window_backdrop_settings() -> WindowBackdropSettings {
    active_settings()
        .read()
        .map(|v| v.clone())
        .unwrap_or_default()
}

pub fn set_window_backdrop_settings(settings: WindowBackdropSettings) {
    if let Ok(mut slot) = active_settings().write() {
        *slot = settings;
    }
    clear_runtime_caches();
}

fn alpha_to_u8(opacity: f32) -> u8 {
    (opacity.clamp(0.0, 1.0) * 255.0).round() as u8
}

fn kind_image_opacity_scale(kind: WindowBackdropKind) -> f32 {
    match kind {
        WindowBackdropKind::Main => 0.86,
        WindowBackdropKind::Sequence => 0.56,
        WindowBackdropKind::Splicing => 0.28,
        WindowBackdropKind::Pool => 0.35,
        WindowBackdropKind::Configuration => 0.48,
        WindowBackdropKind::Help => 0.44,
        WindowBackdropKind::AgentAssistant => 0.50,
        WindowBackdropKind::SyntheticBiology => 0.54,
        WindowBackdropKind::PcrDesigner => 1.0,
    }
}

fn kind_tint_opacity_scale(kind: WindowBackdropKind) -> f32 {
    match kind {
        WindowBackdropKind::Main => 0.64,
        WindowBackdropKind::Sequence => 0.48,
        WindowBackdropKind::Splicing => 0.34,
        WindowBackdropKind::Pool => 0.38,
        WindowBackdropKind::Configuration => 0.50,
        WindowBackdropKind::Help => 0.46,
        WindowBackdropKind::AgentAssistant => 0.48,
        WindowBackdropKind::SyntheticBiology => 0.52,
        WindowBackdropKind::PcrDesigner => 0.45,
    }
}

fn kind_content_veil_opacity(kind: WindowBackdropKind) -> f32 {
    match kind {
        WindowBackdropKind::Main => 0.24,
        WindowBackdropKind::Sequence => 0.40,
        WindowBackdropKind::Splicing => 0.58,
        WindowBackdropKind::Pool => 0.50,
        WindowBackdropKind::Configuration => 0.40,
        WindowBackdropKind::Help => 0.38,
        WindowBackdropKind::AgentAssistant => 0.42,
        WindowBackdropKind::SyntheticBiology => 0.40,
        WindowBackdropKind::PcrDesigner => 0.20,
    }
}

fn backdrop_texture_hint() -> Vec2 {
    Vec2::splat(BACKDROP_TEXTURE_HINT_PX)
}

fn migrate_legacy_image_path(path: &str) -> String {
    let trimmed = path.trim();
    if trimmed.is_empty() {
        return String::new();
    }
    if PathBuf::from(trimmed).exists() {
        return trimmed.to_string();
    }
    if let Some(suffix) = trimmed.strip_prefix("docs/backgrounds/") {
        let candidate = format!("assets/backgrounds/{suffix}");
        if PathBuf::from(&candidate).exists() {
            return candidate;
        }
    }
    trimmed.to_string()
}

fn migrate_builtin_default_path(path: &str, previous: &str, current: &str) -> String {
    if path.trim() == previous {
        current.to_string()
    } else {
        path.to_string()
    }
}

fn resolve_runtime_asset_uri_uncached(path: &str) -> Option<String> {
    let trimmed = path.trim();
    if trimmed.is_empty() {
        return None;
    }

    // egui file loading expects URI schemes such as file://
    if trimmed.starts_with("file://")
        || trimmed.starts_with("http://")
        || trimmed.starts_with("https://")
        || trimmed.starts_with("bytes://")
    {
        return Some(trimmed.to_string());
    }

    let direct = PathBuf::from(trimmed);
    if direct.exists() {
        return Some(format!("file://{}", direct.to_string_lossy()));
    }

    if let Ok(exe_path) = env::current_exe()
        && let Some(exe_dir) = exe_path.parent()
    {
        let bundled = exe_dir.join("../Resources").join(trimmed);
        if bundled.exists() {
            return Some(format!("file://{}", bundled.to_string_lossy()));
        }
    }
    None
}

fn resolve_runtime_asset_uri(path: &str) -> Option<String> {
    let trimmed = path.trim();
    if trimmed.is_empty() {
        return None;
    }

    if trimmed.starts_with("file://")
        || trimmed.starts_with("http://")
        || trimmed.starts_with("https://")
        || trimmed.starts_with("bytes://")
    {
        return Some(trimmed.to_string());
    }

    if let Ok(cache) = resolved_uri_cache().read()
        && let Some(cached) = cache.get(trimmed)
    {
        return cached.clone();
    }

    let resolved = resolve_runtime_asset_uri_uncached(trimmed);
    if let Ok(mut cache) = resolved_uri_cache().write() {
        cache.insert(trimmed.to_string(), resolved.clone());
    }
    resolved
}

pub fn preload_window_backdrop_images(ctx: &egui::Context, settings: &WindowBackdropSettings) {
    if !settings.enabled || !settings.draw_images || alpha_to_u8(settings.image_opacity) == 0 {
        return;
    }

    for kind in [
        WindowBackdropKind::Main,
        WindowBackdropKind::Sequence,
        WindowBackdropKind::Splicing,
        WindowBackdropKind::Pool,
        WindowBackdropKind::Configuration,
        WindowBackdropKind::Help,
        WindowBackdropKind::AgentAssistant,
        WindowBackdropKind::SyntheticBiology,
        WindowBackdropKind::PcrDesigner,
    ] {
        let Some(resolved_uri) = resolve_runtime_asset_uri(settings.image_path_for_kind(kind))
        else {
            continue;
        };

        let already_warmed = prewarmed_uri_set()
            .read()
            .map(|set| set.contains(&resolved_uri))
            .unwrap_or(false);
        if already_warmed {
            continue;
        }

        match egui::Image::new(resolved_uri.clone())
            .show_loading_spinner(false)
            // Keep one shared texture-size hint across windows to avoid per-window-size
            // cache misses and repeated image decode/resample work.
            .load_for_size(ctx, backdrop_texture_hint())
        {
            Ok(egui::load::TexturePoll::Ready { .. })
            | Ok(egui::load::TexturePoll::Pending { .. }) => {
                if let Ok(mut set) = prewarmed_uri_set().write() {
                    set.insert(resolved_uri);
                }
            }
            Err(_) => {}
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WindowBackdropPreloadStatus {
    pub active: bool,
    pub configured_images: usize,
    pub queued_images: usize,
}

pub fn window_backdrop_preload_status(
    settings: &WindowBackdropSettings,
) -> WindowBackdropPreloadStatus {
    if !settings.enabled || !settings.draw_images || alpha_to_u8(settings.image_opacity) == 0 {
        return WindowBackdropPreloadStatus {
            active: false,
            configured_images: 0,
            queued_images: 0,
        };
    }

    let mut configured_uris = HashSet::new();
    for kind in [
        WindowBackdropKind::Main,
        WindowBackdropKind::Sequence,
        WindowBackdropKind::Splicing,
        WindowBackdropKind::Pool,
        WindowBackdropKind::Configuration,
        WindowBackdropKind::Help,
        WindowBackdropKind::AgentAssistant,
        WindowBackdropKind::SyntheticBiology,
        WindowBackdropKind::PcrDesigner,
    ] {
        if let Some(uri) = resolve_runtime_asset_uri(settings.image_path_for_kind(kind)) {
            configured_uris.insert(uri);
        }
    }

    let queued_images = prewarmed_uri_set()
        .read()
        .map(|set| {
            configured_uris
                .iter()
                .filter(|uri| set.contains(*uri))
                .count()
        })
        .unwrap_or(0);

    WindowBackdropPreloadStatus {
        active: true,
        configured_images: configured_uris.len(),
        queued_images,
    }
}

fn cover_uv_rect(texture_size: Vec2, target_size: Vec2) -> Rect {
    if texture_size.x <= 0.0
        || texture_size.y <= 0.0
        || target_size.x <= 0.0
        || target_size.y <= 0.0
    {
        return Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0));
    }

    let image_aspect = texture_size.x / texture_size.y;
    let target_aspect = target_size.x / target_size.y;
    if !image_aspect.is_finite() || !target_aspect.is_finite() {
        return Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0));
    }

    if image_aspect > target_aspect {
        // Wider image: crop horizontal edges.
        let visible_fraction = (target_aspect / image_aspect).clamp(0.0, 1.0);
        let margin = (1.0 - visible_fraction) * 0.5;
        Rect::from_min_max(egui::pos2(margin, 0.0), egui::pos2(1.0 - margin, 1.0))
    } else if image_aspect < target_aspect {
        // Taller image: crop vertical edges.
        let visible_fraction = (image_aspect / target_aspect).clamp(0.0, 1.0);
        let margin = (1.0 - visible_fraction) * 0.5;
        Rect::from_min_max(egui::pos2(0.0, margin), egui::pos2(1.0, 1.0 - margin))
    } else {
        Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0))
    }
}

pub fn validate_window_backdrop_image_path(path: &str) -> Result<String, String> {
    let trimmed = path.trim();
    if trimmed.is_empty() {
        return Err("No image path configured".to_string());
    }
    resolve_runtime_asset_uri(trimmed).ok_or_else(|| {
        "Path not found in filesystem or app bundle Resources/<path> lookup.".to_string()
    })
}

fn color_with_alpha(color: Color32, alpha: u8) -> Color32 {
    Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), alpha)
}

fn paint_vertical_gradient(painter: &egui::Painter, rect: Rect, top: Color32, bottom: Color32) {
    let mut mesh = egui::Mesh::default();
    mesh.colored_vertex(rect.left_top(), top);
    mesh.colored_vertex(rect.right_top(), top);
    mesh.colored_vertex(rect.left_bottom(), bottom);
    mesh.colored_vertex(rect.right_bottom(), bottom);
    mesh.add_triangle(0, 1, 2);
    mesh.add_triangle(1, 3, 2);
    painter.add(egui::Shape::mesh(mesh));
}

fn backdrop_gradient_colors(
    settings: &WindowBackdropSettings,
    kind: WindowBackdropKind,
    image_available: bool,
) -> (Color32, Color32) {
    if image_available {
        settings.gradient_colors_for_kind(kind)
    } else {
        (
            Color32::from_rgb(
                MISSING_IMAGE_GRADIENT_START_RGB[0],
                MISSING_IMAGE_GRADIENT_START_RGB[1],
                MISSING_IMAGE_GRADIENT_START_RGB[2],
            ),
            Color32::from_rgb(
                MISSING_IMAGE_GRADIENT_END_RGB[0],
                MISSING_IMAGE_GRADIENT_END_RGB[1],
                MISSING_IMAGE_GRADIENT_END_RGB[2],
            ),
        )
    }
}

pub fn paint_window_backdrop(
    ui: &mut Ui,
    kind: WindowBackdropKind,
    settings: &WindowBackdropSettings,
) {
    if !settings.enabled {
        return;
    }

    // Prefer the visible clip when hosted child windows are embedded so the
    // backdrop does not visually spill beyond the hosted shell.
    let rect = resolve_window_backdrop_paint_rect(ui.clip_rect(), ui.max_rect())
        .expand(BACKDROP_OVERDRAW_PX);
    let image_requested = settings.draw_images && settings.image_opacity > 0.0;
    let resolved_image = image_requested
        .then(|| resolve_runtime_asset_uri(settings.image_path_for_kind(kind).trim()))
        .flatten();
    let image_missing = image_requested && resolved_image.is_none();

    // Keep a warm, low-contrast palette for configured imagery. A missing or
    // unreadable image deliberately switches to the same muted neutral placeholder
    // on every window role, so absent local assets never produce a blank panel.
    let (base_accent, gradient_end) = backdrop_gradient_colors(settings, kind, !image_missing);
    let accent = if image_missing {
        base_accent
    } else {
        let blend = BACKDROP_WARM_ACCENT_BLEND.clamp(0.0, 1.0);
        let mixed_r = ((base_accent.r() as f32 * (1.0 - blend))
            + (BACKDROP_WARM_ACCENT_RGB[0] as f32 * blend))
            .round()
            .clamp(0.0, 255.0) as u8;
        let mixed_g = ((base_accent.g() as f32 * (1.0 - blend))
            + (BACKDROP_WARM_ACCENT_RGB[1] as f32 * blend))
            .round()
            .clamp(0.0, 255.0) as u8;
        let mixed_b = ((base_accent.b() as f32 * (1.0 - blend))
            + (BACKDROP_WARM_ACCENT_RGB[2] as f32 * blend))
            .round()
            .clamp(0.0, 255.0) as u8;
        Color32::from_rgb(mixed_r, mixed_g, mixed_b).gamma_multiply(BACKDROP_TINT_BRIGHTEN_GAMMA)
    };
    let tint_alpha = alpha_to_u8(
        settings.tint_opacity * BACKDROP_TINT_OPACITY_SCALE * kind_tint_opacity_scale(kind),
    );
    let image_alpha = alpha_to_u8(
        settings.image_opacity * BACKDROP_IMAGE_OPACITY_SCALE * kind_image_opacity_scale(kind),
    );
    let painter = ui.painter_at(rect);

    // Provide a deterministic light base so image/tint do not blend against a dark panel clear color.
    let base_blend = BACKDROP_BASE_ACCENT_BLEND.clamp(0.0, 1.0);
    let base_r = ((BACKDROP_BASE_FILL_RGB[0] as f32 * (1.0 - base_blend))
        + (accent.r() as f32 * base_blend))
        .round()
        .clamp(0.0, 255.0) as u8;
    let base_g = ((BACKDROP_BASE_FILL_RGB[1] as f32 * (1.0 - base_blend))
        + (accent.g() as f32 * base_blend))
        .round()
        .clamp(0.0, 255.0) as u8;
    let base_b = ((BACKDROP_BASE_FILL_RGB[2] as f32 * (1.0 - base_blend))
        + (accent.b() as f32 * base_blend))
        .round()
        .clamp(0.0, 255.0) as u8;
    painter.rect_filled(rect, 0.0, Color32::from_rgb(base_r, base_g, base_b));

    if image_alpha > 0 {
        if let Some(resolved_uri) = resolved_image {
            let image_tint = Color32::from_rgba_unmultiplied(
                BACKDROP_IMAGE_TINT_RGB[0],
                BACKDROP_IMAGE_TINT_RGB[1],
                BACKDROP_IMAGE_TINT_RGB[2],
                image_alpha,
            );
            match egui::Image::new(resolved_uri)
                .show_loading_spinner(false)
                // Use a stable texture-size hint instead of current viewport dimensions,
                // so opening differently sized windows does not trigger extra reload paths.
                .load_for_size(ui.ctx(), backdrop_texture_hint())
            {
                Ok(egui::load::TexturePoll::Ready { texture }) => {
                    let uv = cover_uv_rect(texture.size, rect.size());
                    painter.image(texture.id, rect, uv, image_tint);
                }
                Ok(egui::load::TexturePoll::Pending { .. }) => {
                    // Keep repainting while the backdrop is loading, but do not show
                    // a spinner arc for full-window background images.
                    ui.ctx().request_repaint();
                }
                Err(_) => {
                    // Keep tint/watermark fallback only when image loading fails.
                }
            }
        }
    }

    let gradient_alpha = if image_missing {
        alpha_to_u8(MISSING_IMAGE_GRADIENT_OPACITY)
    } else {
        tint_alpha
    };
    if gradient_alpha > 0 {
        paint_vertical_gradient(
            &painter,
            rect,
            color_with_alpha(accent, gradient_alpha),
            color_with_alpha(
                if image_missing {
                    gradient_end
                } else {
                    gradient_end.gamma_multiply(BACKDROP_TINT_BRIGHTEN_GAMMA)
                },
                gradient_alpha,
            ),
        );
    }

    let veil_alpha = alpha_to_u8(kind_content_veil_opacity(kind));
    if veil_alpha > 0 {
        painter.rect_filled(
            rect,
            0.0,
            Color32::from_rgba_unmultiplied(
                BACKDROP_CONTENT_VEIL_RGB[0],
                BACKDROP_CONTENT_VEIL_RGB[1],
                BACKDROP_CONTENT_VEIL_RGB[2],
                veil_alpha,
            ),
        );
    }

    if image_missing || settings.show_text_watermark {
        let text_color = Color32::from_rgba_unmultiplied(244, 255, 242, alpha_to_u8(0.13));
        painter.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            if image_missing {
                format!("GENtle · {}", kind.label())
            } else {
                kind.label().to_string()
            },
            egui::FontId::proportional((rect.height() * 0.12).clamp(32.0, 128.0)),
            text_color,
        );
    }
}

/// Paint the UniProt watermark behind the fixed Protein Evidence viewport.
pub fn paint_protein_evidence_backdrop(ui: &Ui, settings: &WindowBackdropSettings) {
    let alpha = alpha_to_u8(settings.image_opacity * 0.7);
    if !settings.enabled || !settings.draw_images || alpha == 0 {
        return;
    }
    let rect = ui.max_rect().intersect(ui.clip_rect());
    if !rect.is_positive() {
        return;
    }
    let logo = egui::Image::new(egui::include_image!(
        "../../../assets/backgrounds/uniprot-logo.img.0df091.svg"
    ));
    match logo.load_for_size(ui.ctx(), backdrop_texture_hint()) {
        Ok(egui::load::TexturePoll::Ready { texture }) => {
            if let Some(logo_rect) = protein_evidence_logo_rect(rect, texture.size) {
                ui.painter_at(rect).image(
                    texture.id,
                    logo_rect,
                    Rect::from_min_max(egui::Pos2::ZERO, egui::pos2(1.0, 1.0)),
                    Color32::from_rgba_unmultiplied(255, 255, 255, alpha),
                );
            }
        }
        Ok(egui::load::TexturePoll::Pending { .. }) => ui.ctx().request_repaint(),
        Err(_) => {} // Leave the normal window background intact.
    }
}

fn protein_evidence_logo_rect(bounds: Rect, image_size: Vec2) -> Option<Rect> {
    if image_size.x <= 0.0 || image_size.y <= 0.0 {
        return None;
    }
    let scale = 0.72 * (bounds.width() / image_size.x).min(bounds.height() / image_size.y);
    (scale.is_finite() && scale > 0.0)
        .then(|| Rect::from_center_size(bounds.center(), image_size * scale))
}

fn resolve_window_backdrop_paint_rect(clip_rect: Rect, max_rect: Rect) -> Rect {
    if clip_rect.is_positive()
        && clip_rect.width() <= max_rect.width() + 1.0
        && clip_rect.height() <= max_rect.height() + 1.0
    {
        clip_rect
    } else {
        max_rect
    }
}

pub fn with_window_content_inset<R>(ui: &mut Ui, add_contents: impl FnOnce(&mut Ui) -> R) -> R {
    let outer_rect = ui.available_rect_before_wrap();
    let inset_limit = (outer_rect.width().min(outer_rect.height()) * 0.25).max(0.0);
    let inset = WINDOW_CONTENT_INSET_PX.min(inset_limit).floor() as i8;
    egui::Frame::NONE
        .inner_margin(egui::Margin::same(inset))
        .show(ui, |ui| add_contents(ui))
        .inner
}

#[cfg(test)]
mod tests {
    use super::{
        DEFAULT_AGENT_ASSISTANT_IMAGE_PATH, DEFAULT_BACKDROP_MANIFEST,
        DEFAULT_CONFIGURATION_IMAGE_PATH, DEFAULT_HELP_IMAGE_PATH, DEFAULT_MAIN_IMAGE_PATH,
        DEFAULT_PCR_DESIGNER_GRADIENT_END_RGB, DEFAULT_PCR_DESIGNER_IMAGE_PATH,
        DEFAULT_PCR_DESIGNER_TINT_RGB,
        DEFAULT_POOL_IMAGE_PATH, DEFAULT_SEQUENCE_IMAGE_PATH, DEFAULT_SPLICING_IMAGE_PATH,
        DEFAULT_SYNTHETIC_BIOLOGY_IMAGE_PATH, MISSING_IMAGE_GRADIENT_END_RGB,
        MISSING_IMAGE_GRADIENT_OPACITY, MISSING_IMAGE_GRADIENT_START_RGB,
        PREVIOUS_CONFIGURATION_IMAGE_PATH, PREVIOUS_MAIN_IMAGE_PATH, PREVIOUS_POOL_IMAGE_PATH,
        PREVIOUS_SEQUENCE_IMAGE_PATH, WindowBackdropKind, WindowBackdropSettings,
        backdrop_gradient_colors, cover_uv_rect, default_tint_rgb_for_kind,
        kind_content_veil_opacity, kind_image_opacity_scale, kind_tint_opacity_scale,
        manifest_image_path_from, manifest_presets_from, protein_evidence_logo_rect,
        resolve_runtime_asset_uri, resolve_window_backdrop_paint_rect,
    };
    use egui::{Rect, Vec2};

    #[test]
    fn resolve_runtime_asset_uri_preserves_supported_uri_schemes() {
        assert_eq!(
            resolve_runtime_asset_uri("file://assets/backgrounds/Lab_Tubes.jpg").as_deref(),
            Some("file://assets/backgrounds/Lab_Tubes.jpg")
        );
        assert_eq!(
            resolve_runtime_asset_uri("https://example.org/bg.jpg").as_deref(),
            Some("https://example.org/bg.jpg")
        );
        assert_eq!(
            resolve_runtime_asset_uri("bytes://bg.png").as_deref(),
            Some("bytes://bg.png")
        );
    }

    #[test]
    fn resolve_runtime_asset_uri_converts_existing_file_to_file_uri() {
        let tmp = tempfile::NamedTempFile::new().expect("temp file");
        let path = tmp.path().to_string_lossy().to_string();
        let uri = resolve_runtime_asset_uri(&path).expect("resolved file uri");
        assert!(uri.starts_with("file://"));
        assert!(uri.ends_with(&path), "uri='{uri}' path='{path}'");
    }

    #[test]
    fn cover_uv_rect_crops_wider_images_horizontally() {
        let uv = cover_uv_rect(Vec2::new(2000.0, 1000.0), Vec2::new(1000.0, 1000.0));
        assert!(uv.min.x > 0.0);
        assert!(uv.max.x < 1.0);
        assert_eq!(uv.min.y, 0.0);
        assert_eq!(uv.max.y, 1.0);
    }

    #[test]
    fn cover_uv_rect_crops_taller_images_vertically() {
        let uv = cover_uv_rect(Vec2::new(1000.0, 2000.0), Vec2::new(1000.0, 1000.0));
        assert!(uv.min.y > 0.0);
        assert!(uv.max.y < 1.0);
        assert_eq!(uv.min.x, 0.0);
        assert_eq!(uv.max.x, 1.0);
    }

    #[test]
    fn protein_evidence_logo_fits_wide_and_tall_windows_without_cropping() {
        let intrinsic = Vec2::new(640.0, 293.0);
        for size in [Vec2::new(1040.0, 680.0), Vec2::new(680.0, 1040.0)] {
            let bounds = Rect::from_min_size(egui::pos2(20.0, 40.0), size);
            let logo = protein_evidence_logo_rect(bounds, intrinsic).unwrap();
            assert!(bounds.contains_rect(logo));
            assert!((bounds.center() - logo.center()).length() < 0.01);
            assert!((logo.aspect_ratio() - intrinsic.x / intrinsic.y).abs() < 0.0001);
        }
        assert!(protein_evidence_logo_rect(Rect::ZERO, intrinsic).is_none());
    }

    #[test]
    fn resolve_window_backdrop_paint_rect_prefers_clip_rect_inside_max_rect() {
        let max_rect = Rect::from_min_size(egui::pos2(0.0, 0.0), Vec2::new(800.0, 600.0));
        let clip_rect = Rect::from_min_size(egui::pos2(24.0, 32.0), Vec2::new(640.0, 420.0));

        assert_eq!(
            resolve_window_backdrop_paint_rect(clip_rect, max_rect),
            clip_rect
        );
    }

    #[test]
    fn resolve_window_backdrop_paint_rect_falls_back_to_max_rect_for_invalid_clip() {
        let max_rect = Rect::from_min_size(egui::pos2(0.0, 0.0), Vec2::new(800.0, 600.0));
        let invalid_clip = Rect::from_min_size(egui::pos2(0.0, 0.0), Vec2::ZERO);

        assert_eq!(
            resolve_window_backdrop_paint_rect(invalid_clip, max_rect),
            max_rect
        );
    }

    #[test]
    fn default_settings_include_splicing_backdrop_path() {
        let settings = WindowBackdropSettings::default();
        assert_eq!(
            settings.image_path_for_kind(WindowBackdropKind::Splicing),
            DEFAULT_SPLICING_IMAGE_PATH
        );
    }

    #[test]
    fn default_settings_include_agent_assistant_backdrop_path() {
        let settings = WindowBackdropSettings::default();
        assert_eq!(
            settings.image_path_for_kind(WindowBackdropKind::AgentAssistant),
            DEFAULT_AGENT_ASSISTANT_IMAGE_PATH
        );
    }

    #[test]
    fn default_settings_include_synthetic_biology_backdrop_and_gradient() {
        let settings = WindowBackdropSettings::default();
        assert_eq!(
            settings.image_path_for_kind(WindowBackdropKind::SyntheticBiology),
            DEFAULT_SYNTHETIC_BIOLOGY_IMAGE_PATH
        );
        let (start, end) = settings.gradient_colors_for_kind(WindowBackdropKind::SyntheticBiology);
        assert_ne!(start, end);
    }

    #[test]
    fn missing_images_use_one_muted_neutral_placeholder_for_every_kind() {
        let mut settings = WindowBackdropSettings::default();
        settings.main_tint_rgb = [255, 0, 0];
        settings.sequence_tint_rgb = [0, 0, 255];
        let expected = (
            egui::Color32::from_rgb(
                MISSING_IMAGE_GRADIENT_START_RGB[0],
                MISSING_IMAGE_GRADIENT_START_RGB[1],
                MISSING_IMAGE_GRADIENT_START_RGB[2],
            ),
            egui::Color32::from_rgb(
                MISSING_IMAGE_GRADIENT_END_RGB[0],
                MISSING_IMAGE_GRADIENT_END_RGB[1],
                MISSING_IMAGE_GRADIENT_END_RGB[2],
            ),
        );
        assert_eq!(
            backdrop_gradient_colors(&settings, WindowBackdropKind::Main, false),
            expected
        );
        assert_eq!(
            backdrop_gradient_colors(&settings, WindowBackdropKind::Sequence, false),
            expected
        );
        for rgb in [
            MISSING_IMAGE_GRADIENT_START_RGB,
            MISSING_IMAGE_GRADIENT_END_RGB,
        ] {
            let spread = rgb.iter().max().unwrap() - rgb.iter().min().unwrap();
            assert!(spread <= 30, "fallback colour must remain muted: {rgb:?}");
            assert!(
                rgb[1] <= rgb[0].max(rgb[2]) + 12,
                "fallback must not be green-dominant: {rgb:?}"
            );
        }
        assert!(MISSING_IMAGE_GRADIENT_OPACITY <= 0.30);
    }

    #[test]
    fn available_images_use_the_configured_two_color_gradient() {
        let mut settings = WindowBackdropSettings::default();
        settings.main_tint_rgb = [12, 34, 56];
        settings.main_gradient_end_rgb = [78, 90, 123];
        assert_eq!(
            backdrop_gradient_colors(&settings, WindowBackdropKind::Main, true),
            (
                egui::Color32::from_rgb(12, 34, 56),
                egui::Color32::from_rgb(78, 90, 123)
            )
        );
    }

    #[test]
    fn bundled_manifest_declares_unique_roles_and_presets_and_drives_defaults() {
        let rows = DEFAULT_BACKDROP_MANIFEST
            .lines()
            .skip(1)
            .filter(|line| !line.trim().is_empty() && !line.trim_start().starts_with('#'))
            .collect::<Vec<_>>();
        let ids = rows
            .iter()
            .map(|line| line.split('\t').next().unwrap())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(rows.len(), 12);
        assert_eq!(ids.len(), rows.len());
        assert_eq!(
            ids,
            [
                "agent_assistant",
                "configuration",
                "help",
                "main",
                "pcr_designer",
                "pool",
                "preset_bmfz_interior",
                "preset_odin",
                "preset_rostock_market",
                "sequence",
                "splicing",
                "synthetic_biology",
            ]
            .into_iter()
            .collect()
        );

        let settings = WindowBackdropSettings::default();
        assert_eq!(settings.main_image_path, DEFAULT_MAIN_IMAGE_PATH);
        assert_eq!(
            settings.main_image_path,
            "assets/backgrounds/BMFZ_atrium_exterior_at_night.jpg"
        );
        assert_eq!(settings.help_image_path, DEFAULT_HELP_IMAGE_PATH);
        assert_eq!(
            settings.help_image_path,
            "assets/backgrounds/iegt-atrium-interior-at-night.jpg"
        );
    }

    #[test]
    fn malformed_or_incomplete_manifest_uses_explicit_fallback() {
        assert_eq!(
            manifest_image_path_from("window_id\timage_path\nmain\t\n", "main", "fallback.jpg"),
            "fallback.jpg"
        );
        assert_eq!(
            manifest_image_path_from(
                "window_id\timage_path\nmain\tmain.jpg\n",
                "help",
                "help.jpg"
            ),
            "help.jpg"
        );
    }

    #[test]
    fn bundled_preset_parser_retains_titles_and_skips_incomplete_rows() {
        let presets = manifest_presets_from(
            "window_id\timage_path\ttitle\tlocation\n\
             sequence\tassets/sequence.jpg\tColourful bench\tL3.003\n\
             pool\t\tMissing path\tL3.003\n\
             help\tassets/help.jpg\tAtrium\t\n",
        );
        assert_eq!(presets.len(), 2);
        assert_eq!(presets[0].window_id, "sequence");
        assert_eq!(presets[0].title, "Colourful bench");
        assert_eq!(presets[0].location, "L3.003");
        assert_eq!(presets[1].image_path, "assets/help.jpg");
        assert!(presets[1].location.is_empty());
    }

    #[test]
    fn pcr_designer_has_a_bundled_png_and_keeps_custom_styling() {
        let bytes = include_bytes!("../../../assets/backgrounds/PCR_Designer.png");
        assert!(bytes.starts_with(b"\x89PNG\r\n\x1a\n"));
        let kind = WindowBackdropKind::PcrDesigner;
        let mut settings = WindowBackdropSettings::default();
        assert_eq!(settings.image_path_for_kind(kind), DEFAULT_PCR_DESIGNER_IMAGE_PATH);
        assert_ne!(settings.image_path_for_kind(kind), settings.sequence_image_path);
        settings.pcr_designer_image_path = "custom.png".into();
        settings.pcr_designer_tint_rgb = [10, 20, 30];
        settings.draw_images = false;
        let mut restored: WindowBackdropSettings =
            serde_json::from_value(serde_json::to_value(settings).unwrap()).unwrap();
        restored.apply_runtime_defaults_if_legacy();
        assert_eq!(restored.image_path_for_kind(kind), "custom.png");
        assert_eq!(restored.tint_color_for_kind(kind), egui::Color32::from_rgb(10, 20, 30));
        assert!(!restored.draw_images);
    }

    #[test]
    fn bundled_atrium_default_is_a_jpeg_asset() {
        let bytes = include_bytes!("../../../assets/backgrounds/iegt-atrium-interior-at-night.jpg");
        assert!(bytes.len() > 1_000);
        assert_eq!(&bytes[..3], &[0xff, 0xd8, 0xff]);
    }

    #[test]
    fn bundled_bmfz_and_odin_presets_are_jpeg_assets() {
        for bytes in [
            include_bytes!("../../../assets/backgrounds/BMFZ_atrium_exterior_at_night.jpg")
                .as_slice(),
            include_bytes!("../../../assets/backgrounds/BMFZ_atrium_interior_IEGT.jpg").as_slice(),
            include_bytes!("../../../assets/backgrounds/Odin_newfoundland_portrait.jpg").as_slice(),
        ] {
            assert!(bytes.len() > 50_000);
            assert_eq!(&bytes[..3], &[0xff, 0xd8, 0xff]);
        }
    }

    #[test]
    fn bundled_l3003_defaults_are_jpeg_assets() {
        for bytes in [
            include_bytes!("../../../assets/backgrounds/L3003_colourful_workbench.jpg").as_slice(),
            include_bytes!("../../../assets/backgrounds/L3003_colourful_racks.jpg").as_slice(),
            include_bytes!("../../../assets/backgrounds/L3003_extraction_arms.jpg").as_slice(),
        ] {
            assert!(bytes.len() > 50_000);
            assert_eq!(&bytes[..3], &[0xff, 0xd8, 0xff]);
        }
    }

    #[test]
    fn default_settings_include_distinct_splicing_tint() {
        let settings = WindowBackdropSettings::default();
        let sequence = settings.tint_color_for_kind(WindowBackdropKind::Sequence);
        let splicing = settings.tint_color_for_kind(WindowBackdropKind::Splicing);
        assert_ne!(sequence, splicing);
    }

    #[test]
    fn serde_defaults_fill_missing_image_and_color_fields() {
        let legacy_json = r#"{
            "enabled": true,
            "draw_images": true,
            "tint_opacity": 0.16,
            "image_opacity": 0.22,
            "show_text_watermark": false,
            "main_image_path": "assets/backgrounds/legacy_main.jpg"
        }"#;
        let parsed: WindowBackdropSettings =
            serde_json::from_str(legacy_json).expect("deserialize legacy backdrop settings");

        assert_eq!(parsed.main_image_path, "assets/backgrounds/legacy_main.jpg");
        assert_eq!(parsed.sequence_image_path, DEFAULT_SEQUENCE_IMAGE_PATH);
        assert_eq!(parsed.splicing_image_path, DEFAULT_SPLICING_IMAGE_PATH);
        assert_eq!(parsed.pcr_designer_image_path, DEFAULT_PCR_DESIGNER_IMAGE_PATH);
        assert_eq!(parsed.pcr_designer_tint_rgb, DEFAULT_PCR_DESIGNER_TINT_RGB);
        assert_eq!(
            parsed.pcr_designer_gradient_end_rgb,
            DEFAULT_PCR_DESIGNER_GRADIENT_END_RGB
        );
        assert_eq!(
            parsed.synthetic_biology_image_path,
            DEFAULT_SYNTHETIC_BIOLOGY_IMAGE_PATH
        );
        let main_tint = parsed.tint_color_for_kind(WindowBackdropKind::Main);
        let sequence_tint = parsed.tint_color_for_kind(WindowBackdropKind::Sequence);
        assert_ne!(main_tint, egui::Color32::BLACK);
        assert_ne!(sequence_tint, egui::Color32::BLACK);
        let (_, main_end) = parsed.gradient_colors_for_kind(WindowBackdropKind::Main);
        let (_, synthetic_end) =
            parsed.gradient_colors_for_kind(WindowBackdropKind::SyntheticBiology);
        assert_ne!(main_end, egui::Color32::BLACK);
        assert_ne!(synthetic_end, egui::Color32::BLACK);
    }

    #[test]
    fn default_tint_accessor_matches_defaults() {
        let settings = WindowBackdropSettings::default();
        for kind in [
            WindowBackdropKind::Main,
            WindowBackdropKind::Sequence,
            WindowBackdropKind::Splicing,
            WindowBackdropKind::Pool,
            WindowBackdropKind::Configuration,
            WindowBackdropKind::Help,
            WindowBackdropKind::AgentAssistant,
            WindowBackdropKind::SyntheticBiology,
            WindowBackdropKind::PcrDesigner,
        ] {
            let expected = default_tint_rgb_for_kind(kind);
            let actual = settings.tint_color_for_kind(kind);
            assert_eq!(
                actual,
                egui::Color32::from_rgb(expected[0], expected[1], expected[2])
            );
        }
    }

    #[test]
    fn apply_runtime_defaults_clamps_invalid_opacity_values() {
        let mut settings = WindowBackdropSettings {
            tint_opacity: f32::NAN,
            image_opacity: 10.0,
            ..WindowBackdropSettings::default()
        };
        settings.apply_runtime_defaults_if_legacy();
        assert_eq!(settings.tint_opacity, 0.16);
        assert_eq!(settings.image_opacity, 0.25);

        settings.tint_opacity = -1.0;
        settings.image_opacity = -0.2;
        settings.apply_runtime_defaults_if_legacy();
        assert_eq!(settings.tint_opacity, 0.0);
        assert_eq!(settings.image_opacity, 0.0);
    }

    #[test]
    fn runtime_defaults_upgrade_only_previous_bundled_paths() {
        let mut settings = WindowBackdropSettings {
            main_image_path: PREVIOUS_MAIN_IMAGE_PATH.to_string(),
            sequence_image_path: PREVIOUS_SEQUENCE_IMAGE_PATH.to_string(),
            pool_image_path: PREVIOUS_POOL_IMAGE_PATH.to_string(),
            configuration_image_path: PREVIOUS_CONFIGURATION_IMAGE_PATH.to_string(),
            splicing_image_path: "my/custom/lab.jpg".to_string(),
            ..WindowBackdropSettings::default()
        };

        settings.apply_runtime_defaults_if_legacy();

        assert_eq!(settings.main_image_path, DEFAULT_MAIN_IMAGE_PATH);
        assert_eq!(settings.sequence_image_path, DEFAULT_SEQUENCE_IMAGE_PATH);
        assert_eq!(settings.pool_image_path, DEFAULT_POOL_IMAGE_PATH);
        assert_eq!(
            settings.configuration_image_path,
            DEFAULT_CONFIGURATION_IMAGE_PATH
        );
        assert_eq!(settings.splicing_image_path, "my/custom/lab.jpg");
    }

    #[test]
    fn runtime_defaults_preserve_custom_main_image_path() {
        let mut settings = WindowBackdropSettings {
            main_image_path: "my/custom/welcome.jpg".to_string(),
            ..WindowBackdropSettings::default()
        };

        settings.apply_runtime_defaults_if_legacy();

        assert_eq!(settings.main_image_path, "my/custom/welcome.jpg");
    }

    #[test]
    fn sequence_backdrop_uses_stronger_image_and_tint_scales() {
        assert!(kind_image_opacity_scale(WindowBackdropKind::Sequence) >= 0.50);
        assert!(kind_tint_opacity_scale(WindowBackdropKind::Sequence) >= 0.45);
        assert!(kind_content_veil_opacity(WindowBackdropKind::Sequence) <= 0.42);
    }
}
