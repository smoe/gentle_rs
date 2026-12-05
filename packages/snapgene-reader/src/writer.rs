//! Deterministic TLV serialization of the typed SnapGene packet model.

use crate::{
    FeatureDirectionality, NotesRecord, PacketType, PrimerStrand, SequenceTopology, SnapGeneError,
    SnapGeneFile,
};
use quick_xml::escape::escape;
use std::fmt::Write as _;

pub(crate) fn invalid_export(message: impl Into<String>) -> SnapGeneError {
    SnapGeneError::InvalidExport {
        message: message.into(),
    }
}

fn packet(out: &mut Vec<u8>, tag: PacketType, payload: &[u8]) -> Result<(), SnapGeneError> {
    let length = u32::try_from(payload.len())
        .map_err(|_| invalid_export("packet exceeds the 32-bit wire length"))?;
    out.push(tag.as_byte());
    out.extend_from_slice(&length.to_be_bytes());
    out.extend_from_slice(payload);
    Ok(())
}

fn valid_text(value: &str) -> Result<(), SnapGeneError> {
    if value.chars().any(|ch| !matches!(ch, '\t' | '\r' | '\n' | '\u{20}'..='\u{d7ff}' | '\u{e000}'..='\u{fffd}' | '\u{10000}'..='\u{10ffff}')) {
        return Err(invalid_export("metadata contains a character forbidden in XML 1.0"));
    }
    Ok(())
}

fn attr(xml: &mut String, key: &str, value: &str) -> Result<(), SnapGeneError> {
    valid_text(value)?;
    write!(xml, " {key}=\"{}\"", escape(value)).unwrap();
    Ok(())
}

fn optional_attr(xml: &mut String, key: &str, value: Option<&str>) -> Result<(), SnapGeneError> {
    if let Some(value) = value {
        attr(xml, key, value)?;
    }
    Ok(())
}

fn element(xml: &mut String, key: &str, value: Option<&str>) -> Result<(), SnapGeneError> {
    if let Some(value) = value {
        valid_text(value)?;
        write!(xml, "<{key}>{}</{key}>", escape(value)).unwrap();
    }
    Ok(())
}

fn bool_text(value: bool) -> &'static str {
    if value { "1" } else { "0" }
}

fn range(file: &SnapGeneFile, start: usize, end: usize) -> Result<String, SnapGeneError> {
    let length = file.dna.sequence.len();
    if start == 0
        || end == 0
        || start > length
        || end > length
        || (start > end && file.dna.topology != SequenceTopology::Circular)
    {
        return Err(invalid_export(format!(
            "range {start}-{end} is invalid for this {length}-base record"
        )));
    }
    Ok(format!("{start}-{end}"))
}

fn features_xml(file: &SnapGeneFile) -> Result<String, SnapGeneError> {
    let mut xml = format!("<Features nextValidID=\"{}\">", file.features.len());
    for (id, feature) in file.features.iter().enumerate() {
        if feature.segments.is_empty() || feature.feature_type.trim().is_empty() {
            return Err(invalid_export(
                "feature requires a type and at least one segment",
            ));
        }
        write!(xml, "<Feature id=\"{id}\"").unwrap();
        optional_attr(&mut xml, "name", feature.name.as_deref())?;
        attr(&mut xml, "type", &feature.feature_type)?;
        let direction = match feature.directionality {
            FeatureDirectionality::None => "0",
            FeatureDirectionality::Forward => "1",
            FeatureDirectionality::Reverse => "2",
        };
        attr(&mut xml, "directionality", direction)?;
        xml.push('>');
        for segment in &feature.segments {
            xml.push_str("<Segment");
            attr(
                &mut xml,
                "range",
                &range(file, segment.start_1based, segment.end_1based)?,
            )?;
            optional_attr(&mut xml, "name", segment.name.as_deref())?;
            optional_attr(&mut xml, "color", segment.color.as_deref())?;
            optional_attr(&mut xml, "type", segment.segment_type.as_deref())?;
            if segment.translated {
                attr(&mut xml, "translated", "1")?;
            }
            xml.push_str("/>");
        }
        for qualifier in &feature.qualifiers {
            if qualifier.name.trim().is_empty() {
                return Err(invalid_export("feature qualifier has no name"));
            }
            xml.push_str("<Q");
            attr(&mut xml, "name", &qualifier.name)?;
            xml.push('>');
            for value in &qualifier.values {
                xml.push_str("<V");
                optional_attr(&mut xml, "text", value.text.as_deref())?;
                optional_attr(&mut xml, "predef", value.predefined.as_deref())?;
                if let Some(integer) = value.integer {
                    attr(&mut xml, "int", &integer.to_string())?;
                }
                xml.push_str("/>");
            }
            xml.push_str("</Q>");
        }
        xml.push_str("</Feature>");
    }
    xml.push_str("</Features>");
    Ok(xml)
}

fn primers_xml(file: &SnapGeneFile) -> Result<String, SnapGeneError> {
    let mut xml = format!("<Primers nextValidID=\"{}\">", file.primers.len());
    if let Some(params) = &file.primer_hybridization_params {
        if !params.min_melting_temperature_c.is_finite() {
            return Err(invalid_export("non-finite primer temperature threshold"));
        }
        xml.push_str("<HybridizationParams");
        attr(
            &mut xml,
            "minContinuousMatchLen",
            &params.min_continuous_match_len.to_string(),
        )?;
        attr(
            &mut xml,
            "minMeltingTemperature",
            &params.min_melting_temperature_c.to_string(),
        )?;
        attr(&mut xml, "allowMismatch", bool_text(params.allow_mismatch))?;
        attr(
            &mut xml,
            "showAdditionalFivePrimeMatches",
            bool_text(params.show_additional_five_prime_matches),
        )?;
        if let Some(annealing) = params.minimum_five_prime_annealing {
            attr(
                &mut xml,
                "minimumFivePrimeAnnealing",
                &annealing.to_string(),
            )?;
        }
        xml.push_str("/>");
    }
    for (id, primer) in file.primers.iter().enumerate() {
        write!(xml, "<Primer id=\"{id}\"").unwrap();
        optional_attr(&mut xml, "name", primer.name.as_deref())?;
        optional_attr(&mut xml, "sequence", primer.sequence.as_deref())?;
        optional_attr(&mut xml, "description", primer.description.as_deref())?;
        xml.push('>');
        for site in &primer.binding_sites {
            xml.push_str("<BindingSite");
            attr(
                &mut xml,
                "location",
                &range(file, site.location_start_1based, site.location_end_1based)?,
            )?;
            attr(
                &mut xml,
                "boundStrand",
                bool_text(site.bound_strand == PrimerStrand::Reverse),
            )?;
            attr(&mut xml, "simplified", bool_text(site.simplified))?;
            optional_attr(&mut xml, "annealedBases", site.annealed_bases.as_deref())?;
            if let Some(temperature) = site.melting_temperature_c {
                if !temperature.is_finite() {
                    return Err(invalid_export("non-finite primer site temperature"));
                }
                attr(&mut xml, "meltingTemperature", &temperature.to_string())?;
            }
            xml.push_str("/>");
        }
        xml.push_str("</Primer>");
    }
    xml.push_str("</Primers>");
    Ok(xml)
}

fn notes_xml(notes: &NotesRecord) -> Result<String, SnapGeneError> {
    let mut xml = String::from("<Notes>");
    for (key, value) in [
        ("UUID", notes.uuid.as_deref()),
        ("Type", notes.sequence_type.as_deref()),
        (
            "ConfirmedExperimentally",
            notes.confirmed_experimentally.map(bool_text),
        ),
        ("AccessionNumber", notes.accession_number.as_deref()),
        ("CustomMapLabel", notes.custom_map_label.as_deref()),
        (
            "UseCustomMapLabel",
            notes.use_custom_map_label.map(bool_text),
        ),
        ("Description", notes.description.as_deref()),
        ("CreatedBy", notes.created_by.as_deref()),
        ("Organism", notes.organism.as_deref()),
        ("SequenceClass", notes.sequence_class.as_deref()),
        ("TransformedInto", notes.transformed_into.as_deref()),
        ("Comments", notes.comments.as_deref()),
    ] {
        element(&mut xml, key, value)?;
    }
    for (key, date, time) in [
        (
            "Created",
            notes.created_on.as_deref(),
            notes.created_utc.as_deref(),
        ),
        (
            "LastModified",
            notes.last_modified_on.as_deref(),
            notes.last_modified_utc.as_deref(),
        ),
    ] {
        if date.is_some() || time.is_some() {
            write!(xml, "<{key}").unwrap();
            optional_attr(&mut xml, "UTC", time)?;
            let date = date.unwrap_or_default();
            valid_text(date)?;
            write!(xml, ">{}</{key}>", escape(date)).unwrap();
        }
    }
    xml.push_str("</Notes>");
    Ok(xml)
}

/// Encode the typed model in a canonical packet order. This is not a byte-for-byte
/// reserialization of the input file: opaque packets follow the typed packets.
pub fn write_bytes(file: &SnapGeneFile) -> Result<Vec<u8>, SnapGeneError> {
    if file.sequence_kind != 1
        || file.dna.sequence.is_empty()
        || !file
            .dna
            .sequence
            .bytes()
            .all(|base| b"ACGTRYSWKMBDHVN".contains(&base.to_ascii_uppercase()))
    {
        return Err(invalid_export("expected nonempty IUPAC DNA"));
    }
    let mut out = Vec::new();
    let mut cookie = *b"SnapGene\0\0\0\0\0\0";
    cookie[8..10].copy_from_slice(&file.sequence_kind.to_be_bytes());
    cookie[10..12].copy_from_slice(&file.export_version.to_be_bytes());
    cookie[12..14].copy_from_slice(&file.import_version.to_be_bytes());
    packet(&mut out, PacketType::Cookie, &cookie)?;

    let mut dna = Vec::new();
    dna.push((file.dna.flags & !1) | u8::from(file.dna.topology == SequenceTopology::Circular));
    dna.extend_from_slice(file.dna.sequence.as_bytes());
    packet(&mut out, PacketType::Dna, &dna)?;
    if let Some(notes) = &file.notes {
        packet(&mut out, PacketType::Notes, notes_xml(notes)?.as_bytes())?;
    }
    if !file.features.is_empty() {
        packet(
            &mut out,
            PacketType::Features,
            features_xml(file)?.as_bytes(),
        )?;
    }
    if !file.primers.is_empty() || file.primer_hybridization_params.is_some() {
        packet(&mut out, PacketType::Primers, primers_xml(file)?.as_bytes())?;
    }
    if let Some(props) = &file.additional_sequence_properties {
        let mut xml = String::from("<AdditionalSequenceProperties>");
        element(
            &mut xml,
            "UpstreamStickiness",
            props
                .upstream_stickiness
                .map(|value| value.to_string())
                .as_deref(),
        )?;
        element(
            &mut xml,
            "DownstreamStickiness",
            props
                .downstream_stickiness
                .map(|value| value.to_string())
                .as_deref(),
        )?;
        element(
            &mut xml,
            "UpstreamModification",
            props.upstream_modification.as_deref(),
        )?;
        element(
            &mut xml,
            "DownstreamModification",
            props.downstream_modification.as_deref(),
        )?;
        xml.push_str("</AdditionalSequenceProperties>");
        packet(
            &mut out,
            PacketType::AdditionalSequenceProperties,
            xml.as_bytes(),
        )?;
    }
    for raw in &file.extra_packets {
        if !matches!(
            PacketType::from_byte(raw.packet_type.as_byte()),
            PacketType::Unknown(_)
        ) {
            return Err(invalid_export(
                "an opaque packet conflicts with a typed packet",
            ));
        }
        packet(&mut out, raw.packet_type, &raw.payload)?;
    }
    Ok(out)
}
