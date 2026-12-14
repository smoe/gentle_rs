//! Baseline synthetic fixture: a 160x220 image, recreated by synthetic_png.
//! The explicitly named TapeStation test also uses owner-approved public real
//! images; provenance and annotation-assisted coordinates live beside the PDFs
//! in test_files/fixtures/gel_images/tapestation_26r266/README.md.
//! Tests cover measured-gel math, import, engine persistence, shell parity and exports.

use super::*;
use crate::engine::{Engine, GentleEngine, Operation, ProjectState};
use crate::engine_shell::{execute_shell_command, parse_shell_tokens};
use std::sync::Arc;

pub(crate) fn tapestation_request(
    manifest: &serde_json::Value,
    case: &serde_json::Value,
) -> GelImageAnalysisRequest {
    let source = manifest["sources"]
        .as_array()
        .unwrap()
        .iter()
        .find(|row| row["id"] == case["source"])
        .unwrap();
    let center_x = |id: &str| {
        source["lanes"]
            .as_array()
            .unwrap()
            .iter()
            .find(|row| row["id"] == id)
            .unwrap()["center_x"]
            .as_f64()
            .unwrap()
    };
    let calibration = case["calibration_lane"].as_str().unwrap();
    let mut lane_ids = vec![calibration];
    lane_ids.extend(
        case["sample_lanes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|id| id.as_str().unwrap()),
    );
    GelImageAnalysisRequest {
        report_id: case["id"].as_str().unwrap().into(),
        image_id: source["id"].as_str().unwrap().into(),
        image_sha256: source["image_sha256"].as_str().unwrap().into(),
        size_kind: GelSizeKind::LinearDnaBp,
        migration: GelMigrationDirection::Down,
        lanes: lane_ids
            .into_iter()
            .map(|id| GelImageLane {
                id: id.into(),
                label: id.into(),
                min: GelImagePoint {
                    x: center_x(id) - 31.5,
                    y: 100.0,
                },
                max: GelImagePoint {
                    x: center_x(id) + 31.5,
                    y: 640.0,
                },
            })
            .collect(),
        ladder: GelImageLadder {
            lane_id: calibration.into(),
            label: "D5000 100-5000 bp".into(),
            source: case["ladder_source"].as_str().unwrap().into(),
            gel_system: None,
            prestained: false,
            bands: case["references"]
                .as_array()
                .unwrap()
                .iter()
                .map(|row| GelLadderBand {
                    id: format!("ref_{}", row[0].as_u64().unwrap()),
                    size: row[0].as_f64().unwrap(),
                    center: GelImagePoint {
                        x: center_x(calibration),
                        y: row[1].as_f64().unwrap(),
                    },
                })
                .collect(),
        },
        sample_bands: case["bands"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                let id = row["id"].as_str().unwrap();
                let lane = row["lane"].as_str().unwrap();
                GelSampleBand {
                    id: id.into(),
                    lane_id: lane.into(),
                    label: id.into(),
                    center: GelImagePoint {
                        x: center_x(lane),
                        y: row["y"].as_f64().unwrap(),
                    },
                    position_half_width_px: Some(1.0),
                }
            })
            .collect(),
    }
}

#[test]
fn tapestation_real_images_preserve_sources_and_match_vendor_peak_sizes() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("test_files/fixtures/gel_images/tapestation_26r266");
    let manifest: serde_json::Value =
        serde_json::from_slice(&std::fs::read(root.join("manifest.json")).unwrap()).unwrap();
    let mut engine = GentleEngine::from_state(ProjectState::default());
    for source in manifest["sources"].as_array().unwrap() {
        let pdf = std::fs::read(root.join(source["pdf"].as_str().unwrap())).unwrap();
        assert_eq!(
            sha256_hex_bytes(&pdf),
            source["pdf_sha256"].as_str().unwrap()
        );
        let result = engine
            .apply(Operation::ImportGelImage {
                request: GelImageImportRequest {
                    image_id: source["id"].as_str().unwrap().into(),
                    path: root
                        .join(source["image"].as_str().unwrap())
                        .to_str()
                        .unwrap()
                        .into(),
                    tiff_page: None,
                },
            })
            .unwrap();
        let descriptor = result.gel_image.unwrap();
        assert_eq!(descriptor.sha256, source["image_sha256"].as_str().unwrap());
        assert_eq!((descriptor.width, descriptor.height), (1375, 731));
    }
    let tolerance = manifest["comparison_relative_tolerance"].as_f64().unwrap();
    let (mut sample_comparisons, mut ladder_comparisons, mut missing_vendor, mut outside) =
        (0, 0, 0, 0);
    let directory = tempfile::tempdir().unwrap();
    for case in manifest["cases"].as_array().unwrap() {
        let request = tapestation_request(&manifest, case);
        assert!(
            request
                .ladder
                .bands
                .iter()
                .all(|band| (100.0..=5000.0).contains(&band.size))
        );
        let result = engine
            .apply(Operation::AnalyzeGelImage {
                request: Box::new(request.clone()),
            })
            .unwrap();
        let report = result.gel_image_analysis.unwrap();
        assert_eq!(
            report.estimates.len(),
            case["bands"].as_array().unwrap().len()
        );
        for band in case["bands"].as_array().unwrap() {
            let measured = report
                .estimates
                .iter()
                .find(|row| row.band_id == band["id"].as_str().unwrap())
                .unwrap();
            assert_eq!(measured.lane_id, band["lane"].as_str().unwrap());
            assert_eq!(measured.center.y, band["y"].as_f64().unwrap());
            if band["expected_status"] == "outside_calibrated_range" {
                outside += 1;
                assert_eq!(measured.status, GelBandSizingStatus::OutsideCalibratedRange);
                assert_eq!(measured.estimated_size, None);
                assert!(measured.reference_band_ids.is_empty());
            } else {
                assert_eq!(measured.status, GelBandSizingStatus::Interpolated);
                assert_eq!(measured.reference_band_ids.len(), 2);
                let size = measured.estimated_size.unwrap();
                assert!(size.is_finite() && (100.0..=5000.0).contains(&size));
                if let Some(expected) = band["vendor_peak_bp"].as_f64() {
                    assert!(
                        (size - expected).abs() / expected <= tolerance,
                        "{}: {} vs TapeStation {}",
                        measured.band_id,
                        size,
                        expected
                    );
                    if band["role"] == "cross_ladder_check" {
                        ladder_comparisons += 1;
                    } else {
                        sample_comparisons += 1;
                    }
                } else {
                    missing_vendor += 1;
                }
            }
        }
        let saved = serde_json::to_vec(engine.state()).unwrap();
        let mut reopened = GentleEngine::from_state(serde_json::from_slice(&saved).unwrap());
        let inspected = execute_shell_command(
            &mut reopened,
            &parse_shell_tokens(&[
                "gel-image".into(),
                "inspect".into(),
                request.report_id.clone(),
            ])
            .unwrap(),
        )
        .unwrap();
        assert_eq!(
            inspected.output["result"]["gel_image_analysis"],
            serde_json::to_value(&report).unwrap()
        );
        let svg_path = directory
            .path()
            .join(format!("{} evidence.svg", request.report_id));
        reopened
            .apply(Operation::ExportGelImageAnalysis {
                request: GelImageExportRequest {
                    report_id: request.report_id,
                    path: svg_path.to_str().unwrap().into(),
                    format: GelImageExportFormat::Svg,
                },
            })
            .unwrap();
        let svg = std::fs::read_to_string(svg_path).unwrap();
        assert!(svg.contains(&report.image.sha256));
        assert!(svg.contains("No image warping"));
        assert!(svg.contains("D5000"));
        assert!(svg.contains("100-5000"));
        if report.request.ladder.source.contains("Expired") {
            assert!(svg.contains("Expired"));
        }
    }
    assert_eq!(
        (
            sample_comparisons,
            ladder_comparisons,
            missing_vendor,
            outside
        ),
        (13, 14, 15, 3)
    );
}

fn synthetic_png() -> Vec<u8> {
    let mut pixels = image::GrayImage::from_pixel(160, 220, image::Luma([12]));
    for (x, y) in [(20, 20), (20, 80), (20, 140), (20, 200), (90, 110)] {
        for px in x - 8..=x + 8 {
            for py in y - 1..=y + 1 {
                pixels.put_pixel(px, py, image::Luma([210]));
            }
        }
    }
    let mut bytes = Cursor::new(Vec::new());
    pixels.write_to(&mut bytes, ImageFormat::Png).unwrap();
    bytes.into_inner()
}

fn fixture() -> (GelImageRecord, GelImageAnalysisRequest) {
    let image = import_gel_image_bytes("gel", "synthetic.png", &synthetic_png(), None).unwrap();
    let request = GelImageAnalysisRequest {
        report_id: "sizing".into(),
        image_id: "gel".into(),
        image_sha256: image.descriptor.sha256.clone(),
        size_kind: GelSizeKind::LinearDnaBp,
        migration: GelMigrationDirection::Down,
        lanes: vec![
            GelImageLane {
                id: "marker".into(),
                label: "Custom synthetic ladder".into(),
                min: GelImagePoint { x: 0.0, y: 0.0 },
                max: GelImagePoint { x: 40.0, y: 219.0 },
            },
            GelImageLane {
                id: "sample".into(),
                label: "PCR".into(),
                min: GelImagePoint { x: 60.0, y: 0.0 },
                max: GelImagePoint { x: 130.0, y: 219.0 },
            },
        ],
        ladder: GelImageLadder {
            lane_id: "marker".into(),
            label: "Explicit geometric ladder".into(),
            source: "synthetic: sizes halve every 60 pixels".into(),
            gel_system: None,
            prestained: false,
            bands: [
                (20.0, 2000.0),
                (80.0, 1000.0),
                (140.0, 500.0),
                (200.0, 250.0),
            ]
            .iter()
            .enumerate()
            .map(|(i, &(y, size))| GelLadderBand {
                id: format!("ref{i}"),
                center: GelImagePoint { x: 20.0, y },
                size,
            })
            .collect(),
        },
        sample_bands: vec![GelSampleBand {
            id: "band1".into(),
            lane_id: "sample".into(),
            label: "Unknown PCR band".into(),
            center: GelImagePoint { x: 90.0, y: 110.0 },
            position_half_width_px: Some(30.0),
        }],
    };
    (image, request)
}

#[test]
fn geometric_midpoint_is_not_arithmetic_size_and_localization_is_explicit() {
    let (image, request) = fixture();
    let report = analyze_gel_image(&image.descriptor, &request).unwrap();
    let band = &report.estimates[0];
    assert!((band.estimated_size.unwrap() - (500.0_f64 * 1000.0).sqrt()).abs() < 1e-9);
    let bounds = band.localization_size_bounds.unwrap();
    assert!((bounds[0] - 500.0).abs() < 1e-9 && (bounds[1] - 1000.0).abs() < 1e-9);
    assert_eq!(band.reference_band_ids, ["ref1", "ref2"]);
    assert_eq!(report.algorithm, GEL_CALIBRATION_METHOD);
}

#[test]
fn all_four_migration_directions_preserve_sizes() {
    for direction in [
        GelMigrationDirection::Down,
        GelMigrationDirection::Up,
        GelMigrationDirection::Right,
        GelMigrationDirection::Left,
    ] {
        let (mut image, mut request) = fixture();
        let transform = |p: GelImagePoint| match direction {
            GelMigrationDirection::Down => p,
            GelMigrationDirection::Up => GelImagePoint {
                x: p.x,
                y: 219.0 - p.y,
            },
            GelMigrationDirection::Right => GelImagePoint { x: p.y, y: p.x },
            GelMigrationDirection::Left => GelImagePoint {
                x: 219.0 - p.y,
                y: p.x,
            },
        };
        if matches!(
            direction,
            GelMigrationDirection::Left | GelMigrationDirection::Right
        ) {
            image.descriptor.width = 220;
            image.descriptor.height = 160;
        }
        request.migration = direction;
        for lane in &mut request.lanes {
            let a = transform(lane.min);
            let b = transform(lane.max);
            lane.min = GelImagePoint {
                x: a.x.min(b.x),
                y: a.y.min(b.y),
            };
            lane.max = GelImagePoint {
                x: a.x.max(b.x),
                y: a.y.max(b.y),
            };
        }
        for band in &mut request.ladder.bands {
            band.center = transform(band.center);
        }
        for band in &mut request.sample_bands {
            band.center = transform(band.center);
        }
        let report = analyze_gel_image(&image.descriptor, &request).unwrap();
        assert!((report.estimates[0].estimated_size.unwrap() - 707.1067811865476).abs() < 1e-9);
    }
}

#[test]
fn protein_kda_and_prestained_system_do_not_become_dna_bp() {
    let (image, mut request) = fixture();
    request.size_kind = GelSizeKind::SdsProteinKda;
    for band in &mut request.ladder.bands {
        band.size /= 20.0;
    }
    request.ladder.prestained = true;
    assert!(analyze_gel_image(&image.descriptor, &request).is_err());
    request.ladder.gel_system = Some("synthetic Tris-glycine SDS fixture".into());
    let report = analyze_gel_image(&image.descriptor, &request).unwrap();
    assert!((report.estimates[0].estimated_size.unwrap() - 35.35533905932738).abs() < 1e-9);
    assert!(report.warnings.iter().any(|w| w.contains("Apparent")));
    assert!(
        String::from_utf8(gel_image_analysis_tsv(&report).unwrap())
            .unwrap()
            .contains("sds_protein_kda\tkDa")
    );
}

#[test]
fn outside_range_is_not_extrapolated_and_wide_band_bounds_are_not_invented() {
    let (image, mut request) = fixture();
    request.sample_bands[0].center.y = 215.0;
    let report = analyze_gel_image(&image.descriptor, &request).unwrap();
    assert_eq!(
        report.estimates[0].status,
        GelBandSizingStatus::OutsideCalibratedRange
    );
    assert_eq!(report.estimates[0].estimated_size, None);
    assert_eq!(report.estimates[0].localization_size_bounds, None);
    request.sample_bands[0].center.y = 25.0;
    let report = analyze_gel_image(&image.descriptor, &request).unwrap();
    assert!(report.estimates[0].estimated_size.is_some());
    assert!(report.estimates[0].localization_size_bounds.is_none());
}

#[test]
fn missing_reference_is_not_silently_reassigned_and_two_points_warn() {
    let (image, mut request) = fixture();
    request.ladder.bands.remove(1);
    request.ladder.bands.remove(2);
    request.ladder.bands.reverse();
    let report = analyze_gel_image(&image.descriptor, &request).unwrap();
    assert!((report.estimates[0].estimated_size.unwrap() - 707.1067811865476).abs() < 1e-9);
    assert_eq!(report.estimates[0].reference_band_ids, ["ref0", "ref2"]);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("Only two"))
    );
}

#[test]
fn invalid_assignments_fail_closed() {
    let (image, request) = fixture();
    let invalid: Vec<Box<dyn Fn(&mut GelImageAnalysisRequest)>> = vec![
        Box::new(|r| r.image_sha256 = "wrong".into()),
        Box::new(|r| r.image_id = "other".into()),
        Box::new(|r| r.ladder.bands.truncate(1)),
        Box::new(|r| r.ladder.bands[1].center.y = 20.0),
        Box::new(|r| r.ladder.bands[1].size = 2000.0),
        Box::new(|r| r.ladder.bands[1].size = -1.0),
        Box::new(|r| r.ladder.bands[1].size = f64::NAN),
        Box::new(|r| r.ladder.bands[0].center.x = 100.0),
        Box::new(|r| r.lanes[1].id = "marker".into()),
        Box::new(|r| r.lanes[1].min.x = -1.0),
        Box::new(|r| r.sample_bands[0].id = "ref0".into()),
        Box::new(|r| r.sample_bands[0].center.y = f64::INFINITY),
        Box::new(|r| r.sample_bands[0].center.x = 159.0),
        Box::new(|r| r.sample_bands[0].lane_id = "marker".into()),
        Box::new(|r| r.sample_bands[0].position_half_width_px = Some(-1.0)),
    ];
    for (i, mutate) in invalid.iter().enumerate() {
        let mut changed = request.clone();
        mutate(&mut changed);
        assert!(
            analyze_gel_image(&image.descriptor, &changed).is_err(),
            "case {i}"
        );
    }
}

#[test]
fn original_16bit_data_is_preserved_and_tiff_page_is_explicit() {
    for format in [ImageFormat::Png, ImageFormat::Tiff] {
        let pixels =
            image::ImageBuffer::from_fn(16, 20, |x, y| image::Luma([(x * 3000 + y * 700) as u16]));
        let mut bytes = Cursor::new(Vec::new());
        image::DynamicImage::ImageLuma16(pixels)
            .write_to(&mut bytes, format)
            .unwrap();
        let page = (format == ImageFormat::Tiff).then_some(0);
        if page.is_some() {
            assert!(import_gel_image_bytes("g", "test.tiff", bytes.get_ref(), None).is_err());
            assert!(import_gel_image_bytes("g", "test.tiff", bytes.get_ref(), Some(1)).is_err());
        }
        let image =
            import_gel_image_bytes("g", "/private/patient/test.image", bytes.get_ref(), page)
                .unwrap();
        assert_eq!(
            STANDARD.decode(&image.original_base64).unwrap(),
            *bytes.get_ref()
        );
        assert_eq!(image.descriptor.color_type, "L16");
        assert_eq!(image.descriptor.source_name, "test.image");
        validate_gel_image_record(&image).unwrap();
    }
}

#[test]
fn malformed_or_tampered_images_are_rejected() {
    assert!(import_gel_image_bytes("g", "g.png", b"not a PNG", None).is_err());
    let (mut image, _) = fixture();
    image.descriptor.sha256 = "0".repeat(64);
    assert!(validate_gel_image_record(&image).is_err());
    let (mut image, _) = fixture();
    image.descriptor.width += 1;
    assert!(validate_gel_image_record(&image).is_err());
}

#[test]
fn export_preview_is_rebuilt_from_original_not_mutable_cached_pixels() {
    let (mut image, _) = fixture();
    let original_preview = image.preview_png_base64.clone();
    image.preview_png_base64 = "not the original picture".into();
    assert_eq!(gel_image_export_preview(&image).unwrap(), original_preview);
}

#[test]
fn jpeg_warns_and_oversized_input_is_rejected_before_decoding() {
    let mut bytes = Cursor::new(Vec::new());
    image::RgbImage::new(4, 4)
        .write_to(&mut bytes, ImageFormat::Jpeg)
        .unwrap();
    let image = import_gel_image_bytes("g", "g.jpg", bytes.get_ref(), None).unwrap();
    assert!(
        image
            .descriptor
            .warnings
            .iter()
            .any(|w| w.contains("lossy"))
    );
    assert!(import_gel_image_bytes("g", "g.png", &vec![0; MAX_GEL_IMAGE_BYTES + 1], None).is_err());
}

#[test]
fn manual_workflow_roundtrips_undo_and_export_without_original_path() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("synthetic.png");
    std::fs::write(&input, synthetic_png()).unwrap();
    let (_, request) = fixture();
    let mut engine = GentleEngine::new();
    let import = Operation::ImportGelImage {
        request: GelImageImportRequest {
            image_id: "gel".into(),
            path: input.to_string_lossy().into(),
            tiff_page: None,
        },
    };
    let result = engine.apply(import.clone()).unwrap();
    assert_eq!(result.gel_image.unwrap().sha256, request.image_sha256);
    assert!(engine.apply(import).is_err());
    let shared = engine.state().clone();
    assert!(Arc::ptr_eq(
        &shared.gel_images.images["gel"],
        &engine.state().gel_images.images["gel"]
    ));
    engine
        .apply(Operation::AnalyzeGelImage {
            request: Box::new(request.clone()),
        })
        .unwrap();
    engine.undo_last_operation().unwrap();
    assert!(engine.state().gel_images.analyses.is_empty());
    engine.redo_last_operation().unwrap();
    let state_path = dir.path().join("project.json");
    engine
        .state()
        .save_to_path(state_path.to_str().unwrap())
        .unwrap();
    std::fs::remove_file(&input).unwrap();
    let mut engine = GentleEngine::from_state(
        ProjectState::load_from_path(state_path.to_str().unwrap()).unwrap(),
    );
    for format in [
        GelImageExportFormat::Json,
        GelImageExportFormat::Tsv,
        GelImageExportFormat::Svg,
    ] {
        let path = dir.path().join(format!("export.{format:?}"));
        let op = Operation::ExportGelImageAnalysis {
            request: GelImageExportRequest {
                report_id: "sizing".into(),
                path: path.to_string_lossy().into(),
                format,
            },
        };
        let undo = engine.undo_available();
        engine.apply(op.clone()).unwrap();
        assert_eq!(engine.undo_available(), undo);
        let exported = std::fs::read_to_string(&path).unwrap();
        assert!(!exported.contains(dir.path().to_str().unwrap()));
        assert!(exported.contains(&request.image_sha256));
        assert!(engine.apply(op).is_err());
        assert_eq!(std::fs::read_to_string(path).unwrap(), exported);
        if format == GelImageExportFormat::Svg {
            let tree = resvg::usvg::Tree::from_str(
                &exported,
                &resvg::usvg::Options::default(),
                &resvg::usvg::Resolvers::default(),
            )
            .unwrap();
            assert_eq!(tree.size().width(), 1100.0);
            assert!(exported.contains("data:image/png;base64,"));
            assert!(exported.contains("2000 bp"));
            assert!(exported.contains("707 bp"));
            assert!(exported.contains("Orange: confirmed ladder"));
            assert!(!exported.contains("file://"));
        }
    }
}

#[test]
fn shared_shell_routes_match_typed_engine_and_read_only_inspection() {
    let (image, request) = fixture();
    let mut engine = GentleEngine::new();
    engine
        .state_mut()
        .gel_images
        .images
        .insert("gel".into(), Arc::new(image.clone()));
    let tokens = vec![
        "gel-image".into(),
        "analyze".into(),
        serde_json::to_string(&request).unwrap(),
    ];
    let command = parse_shell_tokens(&tokens).unwrap();
    let result = execute_shell_command(&mut engine, &command).unwrap();
    assert!(result.state_changed);
    let actual: GelImageAnalysisReport =
        serde_json::from_value(result.output["result"]["gel_image_analysis"].clone()).unwrap();
    assert_eq!(
        actual,
        analyze_gel_image(&image.descriptor, &request).unwrap()
    );
    let inspect =
        parse_shell_tokens(&["gel-image".into(), "inspect".into(), "sizing".into()]).unwrap();
    let result = execute_shell_command(&mut engine, &inspect).unwrap();
    assert!(!result.state_changed);
    assert_eq!(
        result.output["result"]["gel_image_analysis"]["request"]["report_id"],
        "sizing"
    );
    let mut invalid = serde_json::to_value(&request).unwrap();
    invalid["automatic_extrapolation"] = true.into();
    assert!(
        parse_shell_tokens(&["gel-image".into(), "analyze".into(), invalid.to_string()]).is_err()
    );
}

#[test]
fn introspection_distinguishes_drafts_from_validated_reports() {
    let (image, request) = fixture();
    let mut engine = GentleEngine::new();
    engine
        .state_mut()
        .gel_images
        .images
        .insert("gel".into(), Arc::new(image));
    engine
        .apply(Operation::SaveGelImageDraft {
            request: Arc::new(request.clone()),
        })
        .unwrap();
    let shell = |engine: &mut GentleEngine, line: &str| {
        let tokens = line
            .split_whitespace()
            .map(str::to_string)
            .collect::<Vec<_>>();
        execute_shell_command(engine, &parse_shell_tokens(&tokens).unwrap())
            .unwrap()
            .output
    };
    let descriptors = shell(&mut engine, "introspect capabilities");
    for (ids, mutating, confirmation) in [
        (["gel-image import", "ImportGelImage"], "true", true),
        (["gel-image save-draft", "SaveGelImageDraft"], "true", true),
        (["gel-image analyze", "AnalyzeGelImage"], "true", true),
        (
            ["gel-image inspect", "InspectGelImageAnalysis"],
            "false",
            false,
        ),
        (
            ["gel-image export", "ExportGelImageAnalysis"],
            "external",
            true,
        ),
    ] {
        for id in ids {
            let descriptor = descriptors["capabilities"]
                .as_array()
                .unwrap()
                .iter()
                .find(|row| row["id"] == id)
                .unwrap();
            assert_eq!(descriptor["annotation_status"], "fact_annotated", "{id}");
            assert_eq!(descriptor["mutating"], mutating, "{id}");
            assert_eq!(descriptor["requires_confirmation"], confirmation, "{id}");
            if id == "gel-image save-draft" || id == "SaveGelImageDraft" {
                assert!(
                    descriptor["effects"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .all(|effect| effect["fact"] != "report.exists")
                );
            }
        }
    }
    let facts = shell(&mut engine, "introspect facts");
    assert!(
        !facts["facts"]["project"]["facts"]
            .as_array()
            .expect("project facts")
            .iter()
            .any(|fact| fact["fact"] == "report.exists" && fact["subject"]["id"] == "sizing")
    );
    for capability in [
        "gel-image inspect",
        "InspectGelImageAnalysis",
        "gel-image export",
        "ExportGelImageAnalysis",
    ] {
        let result = shell(
            &mut engine,
            &format!("introspect readiness {capability} --arg REPORT_ID=sizing"),
        );
        assert_eq!(
            result["readiness"][0]["readiness"], "unknown",
            "a draft is not report evidence: {capability}"
        );
    }
    engine
        .apply(Operation::AnalyzeGelImage {
            request: Box::new(request),
        })
        .unwrap();
    let facts = shell(&mut engine, "introspect facts");
    assert!(
        facts["facts"]["project"]["facts"]
            .as_array()
            .expect("project facts")
            .iter()
            .any(|fact| fact["fact"] == "report.exists"
                && fact["subject"]["id"] == "sizing"
                && fact["value"] == "gel_image_analysis"
                && fact["basis"]["report_kind"] == "gel_image_analysis")
    );
    for capability in [
        "gel-image inspect",
        "InspectGelImageAnalysis",
        "gel-image export",
        "ExportGelImageAnalysis",
    ] {
        let result = shell(
            &mut engine,
            &format!("introspect readiness {capability} --arg REPORT_ID=sizing"),
        );
        assert_eq!(result["readiness"][0]["readiness"], "ready", "{capability}");
    }
    for capability in ["gel-image analyze", "AnalyzeGelImage"] {
        let result = shell(
            &mut engine,
            &format!("introspect verify-effects {capability} --arg REPORT_ID=sizing"),
        );
        assert_eq!(result["verified"], true, "{capability}");
    }
}

#[test]
fn export_rejects_edited_report_and_tracks_external_write_for_safety() {
    let (image, request) = fixture();
    let mut engine = GentleEngine::new();
    engine
        .state_mut()
        .gel_images
        .images
        .insert("gel".into(), Arc::new(image));
    engine
        .apply(Operation::AnalyzeGelImage {
            request: Box::new(request),
        })
        .unwrap();
    Arc::make_mut(
        engine
            .state_mut()
            .gel_images
            .analyses
            .get_mut("sizing")
            .unwrap(),
    )
    .estimates[0]
        .estimated_size = Some(9999.0);
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("bad.svg").to_string_lossy().to_string();
    let op = Operation::ExportGelImageAnalysis {
        request: GelImageExportRequest {
            report_id: "sizing".into(),
            path: path.clone(),
            format: GelImageExportFormat::Svg,
        },
    };
    assert_eq!(
        GentleEngine::collect_run_bundle_export_paths(&op),
        vec![path.clone()]
    );
    assert!(engine.apply(op).is_err());
    assert!(!Path::new(&path).exists());
}
