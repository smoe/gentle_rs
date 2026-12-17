use crate::{
    DnaPacket, FeatureDirectionality, FeatureRecord, FeatureSegment, NotesRecord, PrimerRecord,
    PrimerStrand, QualifierRecord, QualifierValue, SequenceTopology, SnapGeneError, SnapGeneFile,
    writer::invalid_export,
};
use gb_io::seq::{Feature, Location, Seq, Source, Topology};

const DNA_FLAG_DOUBLE_STRANDED: u8 = 0x02;

impl TryFrom<&SnapGeneFile> for Seq {
    type Error = SnapGeneError;

    fn try_from(file: &SnapGeneFile) -> Result<Self, Self::Error> {
        let mut seq = Seq::empty();
        let notes = file.notes.as_ref();
        seq.name = notes
            .and_then(NotesRecord::effective_name)
            .map(ToString::to_string);
        seq.definition = notes.and_then(|notes| notes.description.clone());
        seq.accession = notes.and_then(|notes| notes.accession_number.clone());
        seq.source = notes.and_then(|notes| {
            notes.organism.clone().map(|organism| Source {
                source: organism.clone(),
                organism: Some(organism),
            })
        });
        seq.division = notes
            .map(|notes| notes.division_code().to_string())
            .unwrap_or_default();
        seq.topology = match file.dna.topology {
            SequenceTopology::Circular => Topology::Circular,
            SequenceTopology::Linear => Topology::Linear,
        };
        seq.molecule_type = Some("DNA".to_string());
        seq.seq = file.dna.sequence.as_bytes().to_vec();
        seq.len = Some(seq.seq.len());
        if let Some(notes) = notes {
            if let Some(comments) = notes.comments.clone().filter(|value| !value.is_empty()) {
                seq.comments.push(comments);
            }
            if let Some(created_by) = notes.created_by.clone().filter(|value| !value.is_empty()) {
                seq.comments.push(format!("Created by: {created_by}"));
            }
        }

        for feature in &file.features {
            seq.features.push(feature_to_gb(feature, seq.seq.len())?);
        }
        for primer in &file.primers {
            for feature in primer_to_gb(
                primer,
                file.primer_hybridization_params.as_ref(),
                seq.seq.len(),
            )? {
                seq.features.push(feature);
            }
        }
        Ok(seq)
    }
}

impl TryFrom<&Seq> for SnapGeneFile {
    type Error = SnapGeneError;

    fn try_from(seq: &Seq) -> Result<Self, Self::Error> {
        if let Some(raw) = &seq.molecule_type {
            let molecule = raw.trim().to_ascii_lowercase().replace(['_', '-', ' '], "");
            if !matches!(
                molecule.as_str(),
                "dna" | "dsdna" | "doublestrandeddna" | "double" | "ds"
            ) {
                return Err(invalid_export(
                    "SnapGene DNA export requires a double-stranded DNA record",
                ));
            }
        }
        if seq.contig.is_some() {
            return Err(invalid_export(
                "remote CONTIG geometry cannot be represented",
            ));
        }
        let sequence = std::str::from_utf8(&seq.seq)
            .map_err(|_| invalid_export("sequence is not valid UTF-8 DNA"))?
            .to_owned();
        let features = seq
            .features
            .iter()
            .map(|feature| feature_from_gb(feature, seq.seq.len()))
            .collect::<Result<_, _>>()?;
        let comments = (!seq.comments.is_empty()).then(|| seq.comments.join("\n"));
        let notes = NotesRecord {
            sequence_type: (seq.division == "SYN").then(|| "Synthetic".into()),
            accession_number: seq.accession.clone(),
            custom_map_label: seq.name.clone(),
            use_custom_map_label: seq.name.as_ref().map(|_| true),
            description: seq.definition.clone(),
            organism: seq
                .source
                .as_ref()
                .and_then(|source| source.organism.clone()),
            comments,
            ..Default::default()
        };
        Ok(Self {
            sequence_kind: 1,
            export_version: 1,
            import_version: 1,
            dna: DnaPacket {
                flags: DNA_FLAG_DOUBLE_STRANDED | u8::from(seq.is_circular()),
                sequence,
                topology: if seq.is_circular() {
                    SequenceTopology::Circular
                } else {
                    SequenceTopology::Linear
                },
            },
            features,
            primers: vec![],
            primer_hybridization_params: None,
            notes: Some(notes),
            additional_sequence_properties: None,
            extra_packets: vec![],
        })
    }
}

fn feature_from_gb(feature: &Feature, length: usize) -> Result<FeatureRecord, SnapGeneError> {
    let (directionality, geometry) = match &feature.location {
        Location::Complement(inner) => (FeatureDirectionality::Reverse, inner.as_ref()),
        location => {
            let forward = matches!(
                feature.kind.to_ascii_lowercase().as_str(),
                "gene" | "cds" | "mrna" | "primer_bind"
            );
            (
                if forward {
                    FeatureDirectionality::Forward
                } else {
                    FeatureDirectionality::None
                },
                location,
            )
        }
    };
    let parts = if let Location::Join(parts) = geometry {
        parts.as_slice()
    } else {
        std::slice::from_ref(geometry)
    };
    let mut segments = Vec::new();
    for location in parts {
        let Location::Range((start, before), (end, after)) = location else {
            return Err(invalid_export(format!(
                "feature {} is not a local range or join of ranges on one strand",
                feature.kind
            )));
        };
        if before.0
            || after.0
            || *start < 0
            || start >= end
            || usize::try_from(*end).is_err()
            || *end as usize > length
        {
            return Err(invalid_export(format!(
                "feature {} has an inexact or out-of-range location",
                feature.kind
            )));
        }
        segments.push(FeatureSegment {
            start_1based: *start as usize + 1,
            end_1based: *end as usize,
            name: None,
            color: None,
            segment_type: Some("standard".into()),
            translated: false,
        });
    }
    let name = feature
        .qualifiers
        .iter()
        .filter(|(key, _)| key.eq_ignore_ascii_case("label"))
        .filter_map(|(_, value)| value.as_ref())
        .find(|value| !value.trim().is_empty())
        .cloned()
        .or_else(|| unique_identifier_name(feature, "gene"))
        .or_else(|| unique_identifier_name(feature, "locus_tag"));
    Ok(FeatureRecord {
        name,
        feature_type: feature.kind.to_string(),
        directionality,
        segments,
        qualifiers: feature
            .qualifiers
            .iter()
            .map(|(key, value)| QualifierRecord {
                name: key.to_string(),
                values: vec![QualifierValue {
                    text: value.clone(),
                    predefined: None,
                    integer: None,
                }],
            })
            .collect(),
    })
}

fn unique_identifier_name(feature: &Feature, qualifier: &str) -> Option<String> {
    let mut values = feature
        .qualifiers
        .iter()
        .filter(|(key, _)| key.eq_ignore_ascii_case(qualifier))
        .filter_map(|(_, value)| value.as_deref())
        .map(str::trim)
        .filter(|value| !value.is_empty());
    let first = values.next()?;
    values
        .all(|value| value == first)
        .then(|| first.to_string())
}

fn feature_to_gb(feature: &FeatureRecord, sequence_len: usize) -> Result<Feature, SnapGeneError> {
    let mut qualifiers: Vec<gb_io::seq::Qualifier> = vec![];
    for qualifier in &feature.qualifiers {
        for value in &qualifier.values {
            let text = qualifier_value_text(value);
            qualifiers.push((qualifier.name.clone().into(), text));
        }
    }

    if let Some(name) = feature.name.clone().filter(|value| !value.is_empty()) {
        let has_label = qualifiers.iter().any(|(key, _)| key.as_ref() == "label");
        if !has_label {
            qualifiers.push(("label".to_string().into(), Some(name)));
        }
    }

    let location_text = feature_location_text(feature, sequence_len, false);
    let location =
        Location::from_gb_format(&location_text).map_err(|err| SnapGeneError::InvalidLocation {
            context: "feature",
            location: location_text.clone(),
            message: err.to_string(),
        })?;

    Ok(Feature {
        kind: feature.feature_type.clone().into(),
        location,
        qualifiers,
    })
}

fn primer_to_gb(
    primer: &PrimerRecord,
    params: Option<&crate::HybridizationParams>,
    sequence_len: usize,
) -> Result<Vec<Feature>, SnapGeneError> {
    let mut out = Vec::new();
    for site in primer.visible_binding_sites(params) {
        let strand_is_reverse = matches!(site.bound_strand, PrimerStrand::Reverse);
        let mut location_text = if site.location_start_1based <= site.location_end_1based {
            primer_piece_text(
                site.location_start_1based,
                site.location_end_1based,
                sequence_len,
            )
        } else {
            primer_piece_text(site.location_start_1based, sequence_len, sequence_len)
                + ","
                + &primer_piece_text(1, site.location_end_1based, sequence_len)
        };
        if location_text.contains(',') {
            location_text = format!("join({location_text})");
        }
        if strand_is_reverse {
            location_text = format!("complement({location_text})");
        }
        let location = Location::from_gb_format(&location_text).map_err(|err| {
            SnapGeneError::InvalidLocation {
                context: "primer binding site",
                location: location_text.clone(),
                message: err.to_string(),
            }
        })?;

        let mut qualifiers = Vec::new();
        if let Some(name) = primer.name.clone().filter(|value| !value.is_empty()) {
            qualifiers.push(("label".to_string().into(), Some(name)));
        }
        if let Some(description) = primer.description.clone().filter(|value| !value.is_empty()) {
            qualifiers.push(("note".to_string().into(), Some(description)));
        }
        out.push(Feature {
            kind: "primer_bind".to_string().into(),
            location,
            qualifiers,
        });
    }
    Ok(out)
}

fn feature_location_text(feature: &FeatureRecord, sequence_len: usize, is_primer: bool) -> String {
    let mut pieces = Vec::new();
    for segment in &feature.segments {
        if segment.start_1based <= segment.end_1based {
            pieces.push(range_piece_text(
                segment.start_1based,
                segment.end_1based,
                sequence_len,
                is_primer,
            ));
        } else {
            pieces.push(range_piece_text(
                segment.start_1based,
                sequence_len,
                sequence_len,
                is_primer,
            ));
            pieces.push(range_piece_text(
                1,
                segment.end_1based,
                sequence_len,
                is_primer,
            ));
        }
    }

    let mut location_text = if pieces.len() == 1 {
        pieces.pop().unwrap_or_default()
    } else {
        format!("join({})", pieces.join(","))
    };
    if matches!(feature.directionality, FeatureDirectionality::Reverse) {
        location_text = format!("complement({location_text})");
    }
    location_text
}

fn range_piece_text(
    start_1based: usize,
    end_1based: usize,
    _sequence_len: usize,
    is_primer: bool,
) -> String {
    let (start, end) = if is_primer {
        (start_1based + 1, end_1based + 1)
    } else {
        (start_1based, end_1based)
    };
    format!("{start}..{end}")
}

fn primer_piece_text(start_1based: usize, end_1based: usize, sequence_len: usize) -> String {
    range_piece_text(start_1based, end_1based, sequence_len, true)
}

fn qualifier_value_text(value: &QualifierValue) -> Option<String> {
    value
        .text
        .clone()
        .or_else(|| value.predefined.clone())
        .or_else(|| value.integer.map(|value| value.to_string()))
}
