use snapgene_reader::{
    PacketType, PrimerRecord, SnapGeneError, parse_bytes, parse_path, write_bytes,
};

fn packet(tag: u8, payload: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(1 + 4 + payload.len());
    out.push(tag);
    out.extend_from_slice(&(payload.len() as u32).to_be_bytes());
    out.extend_from_slice(payload);
    out
}

fn cookie() -> Vec<u8> {
    let mut payload = Vec::new();
    payload.extend_from_slice(b"SnapGene");
    payload.extend_from_slice(&1u16.to_be_bytes());
    payload.extend_from_slice(&1u16.to_be_bytes());
    payload.extend_from_slice(&1u16.to_be_bytes());
    packet(0x09, &payload)
}

fn dna(sequence: &str, circular: bool) -> Vec<u8> {
    let mut payload = Vec::with_capacity(sequence.len() + 1);
    payload.push(if circular { 0x01 } else { 0x00 });
    payload.extend_from_slice(sequence.as_bytes());
    packet(0x00, &payload)
}

fn xml_packet(tag: u8, xml: &str) -> Vec<u8> {
    packet(tag, xml.as_bytes())
}

fn assemble(parts: &[Vec<u8>]) -> Vec<u8> {
    let total = parts.iter().map(Vec::len).sum();
    let mut out = Vec::with_capacity(total);
    for part in parts {
        out.extend_from_slice(part);
    }
    out
}

#[test]
fn test_parse_fixture_from_path() {
    let parsed = parse_path("tests/data/toy.small.dna").expect("parse fixture");
    assert_eq!(parsed.dna.sequence.len(), 120);
    assert_eq!(parsed.features.len(), 4);
    assert!(parsed.notes.is_some());
}

#[test]
fn writer_round_trips_synthetic_packets_deterministically() {
    let mut record = parse_path("tests/data/toy.small.dna").unwrap();
    let extra = parse_bytes(&assemble(&[
        cookie(),
        dna(&record.dna.sequence, false),
        xml_packet(0x05, r#"<Primers><HybridizationParams minContinuousMatchLen="4" minMeltingTemperature="10.5" allowMismatch="1" showAdditionalFivePrimeMatches="1" minimumFivePrimeAnnealing="4"/><Primer name="A &amp; B" sequence="ACGT" description="Synthetic self-test"><BindingSite location="2-5" boundStrand="1" meltingTemperature="14.25" annealedBases="ACGT" simplified="0"/></Primer></Primers>"#),
        xml_packet(0x08, "<AdditionalSequenceProperties><UpstreamStickiness>0</UpstreamStickiness><DownstreamStickiness>0</DownstreamStickiness><UpstreamModification>A &amp; B</UpstreamModification></AdditionalSequenceProperties>"),
        packet(0x0d, b"opaque fixture"),
    ])).unwrap();
    record.primers = extra.primers;
    record.primer_hybridization_params = extra.primer_hybridization_params;
    record.additional_sequence_properties = extra.additional_sequence_properties;
    record.extra_packets = extra.extra_packets;
    record.features[1].name = Some("A & \"B\"".into());
    let bytes = write_bytes(&record).unwrap();
    assert_eq!(&bytes[..19], cookie().as_slice());
    assert_eq!(parse_bytes(&bytes).unwrap(), record);
    assert_eq!(write_bytes(&record).unwrap(), bytes);
}

#[test]
fn writer_rejects_invalid_sequence_geometry_and_opaque_typed_packets() {
    let record = parse_path("tests/data/toy.small.dna").unwrap();
    let mut invalid = record.clone();
    invalid.dna.sequence.push('-');
    assert!(matches!(
        write_bytes(&invalid),
        Err(SnapGeneError::InvalidExport { .. })
    ));
    let mut invalid = record.clone();
    invalid.features[0].segments[0].end_1based = record.dna.sequence.len() + 1;
    assert!(matches!(
        write_bytes(&invalid),
        Err(SnapGeneError::InvalidExport { .. })
    ));
    let mut invalid = record;
    invalid.extra_packets.push(snapgene_reader::RawPacket {
        packet_type: PacketType::Unknown(0x00),
        payload: vec![0],
    });
    assert!(matches!(
        write_bytes(&invalid),
        Err(SnapGeneError::InvalidExport { .. })
    ));
}

#[test]
fn test_invalid_cookie_is_rejected() {
    let mut payload = Vec::new();
    payload.extend_from_slice(b"NotGene!");
    payload.extend_from_slice(&1u16.to_be_bytes());
    payload.extend_from_slice(&1u16.to_be_bytes());
    payload.extend_from_slice(&1u16.to_be_bytes());
    let bytes = assemble(&[packet(0x09, &payload), dna("ACGT", false)]);
    let err = parse_bytes(&bytes).expect_err("invalid cookie should fail");
    assert!(matches!(err, SnapGeneError::InvalidCookie { .. }));
}

#[test]
fn test_truncated_packet_is_rejected() {
    let mut bytes = cookie();
    bytes.push(0x00);
    bytes.extend_from_slice(&10u32.to_be_bytes());
    bytes.extend_from_slice(b"ACGT");
    let err = parse_bytes(&bytes).expect_err("truncated payload should fail");
    assert!(matches!(err, SnapGeneError::UnexpectedEof { .. }));
}

#[test]
fn test_missing_dna_packet_is_rejected() {
    let err = parse_bytes(&cookie()).expect_err("missing DNA packet should fail");
    assert!(matches!(err, SnapGeneError::MissingDnaPacket));
}

#[test]
fn test_unknown_packets_are_retained() {
    let bytes = assemble(&[
        cookie(),
        dna("ACGTACGT", false),
        packet(0x03, b"enzyme-state"),
        packet(0x0D, b"display-state"),
    ]);
    let parsed = parse_bytes(&bytes).expect("parse unknown packets");
    assert_eq!(parsed.extra_packets.len(), 2);
    assert_eq!(
        parsed.extra_packets[0].packet_type,
        PacketType::Unknown(0x03)
    );
    assert_eq!(parsed.extra_packets[0].payload, b"enzyme-state");
    assert_eq!(
        parsed.extra_packets[1].packet_type,
        PacketType::Unknown(0x0D)
    );
    assert_eq!(parsed.extra_packets[1].payload, b"display-state");
}

#[cfg(feature = "gb-io")]
#[test]
fn test_joined_feature_segments_roundtrip_to_gb_io() {
    let features_xml = r##"<?xml version="1.0"?><Features><Feature name="joined" type="gene" directionality="1"><Segment range="5-10" color="#ffffff" type="standard"/><Segment range="20-30" color="#ffffff" type="standard"/><Q name="gene"><V text="joinedA"/></Q></Feature></Features>"##;
    let bytes = assemble(&[
        cookie(),
        dna(&"A".repeat(60), false),
        xml_packet(0x0A, features_xml),
    ]);
    let parsed = parse_bytes(&bytes).expect("parse joined feature");
    let seq = gb_io::seq::Seq::try_from(&parsed).expect("adapt to gb_io");
    assert_eq!(seq.features.len(), 1);
    assert_eq!(
        seq.features[0].location.to_gb_format(),
        "join(5..10,20..30)"
    );
}

#[cfg(feature = "gb-io")]
#[test]
fn test_reverse_joined_feature_segments_roundtrip_to_gb_io() {
    let features_xml = r##"<?xml version="1.0"?><Features><Feature name="joined_reverse" type="gene" directionality="2"><Segment range="5-10" color="#ffffff" type="standard"/><Segment range="20-30" color="#ffffff" type="standard"/><Q name="gene"><V text="joinedRev"/></Q></Feature></Features>"##;
    let bytes = assemble(&[
        cookie(),
        dna(&"A".repeat(60), false),
        xml_packet(0x0A, features_xml),
    ]);
    let parsed = parse_bytes(&bytes).expect("parse reverse joined feature");
    let seq = gb_io::seq::Seq::try_from(&parsed).expect("adapt to gb_io");
    assert_eq!(
        seq.features[0].location.to_gb_format(),
        "complement(join(5..10,20..30))"
    );
}

#[cfg(feature = "gb-io")]
#[test]
fn test_wraparound_feature_segments_roundtrip_to_gb_io() {
    let features_xml = r##"<?xml version="1.0"?><Features><Feature name="wrap" type="misc_feature" directionality="1"><Segment range="110-10" color="#ffffff" type="standard"/></Feature></Features>"##;
    let bytes = assemble(&[
        cookie(),
        dna(&"A".repeat(120), true),
        xml_packet(0x0A, features_xml),
    ]);
    let parsed = parse_bytes(&bytes).expect("parse wrap feature");
    let seq = gb_io::seq::Seq::try_from(&parsed).expect("adapt to gb_io");
    let text = seq.features[0].location.to_gb_format();
    assert!(text.contains("110..120"));
    assert!(text.contains("1..10"));
}

#[test]
fn test_primer_binding_visibility_helper_filters_hidden_sites() {
    let primers_xml = r#"<?xml version="1.0"?><Primers><HybridizationParams minContinuousMatchLen="10" minMeltingTemperature="40" allowMismatch="1" showAdditionalFivePrimeMatches="1"/><Primer name="p1" sequence="ATGCATGCATGC" description="demo"><BindingSite location="5-20" boundStrand="0" simplified="1" annealedBases="AAAAAAAAAAAA" meltingTemperature="55"/><BindingSite location="5-20" boundStrand="0" simplified="1" annealedBases="AAAAAAAAAAAA" meltingTemperature="55"/><BindingSite location="30-40" boundStrand="1" simplified="0" annealedBases="AAAAA" meltingTemperature="30"/></Primer></Primers>"#;
    let bytes = assemble(&[
        cookie(),
        dna(&"A".repeat(80), false),
        xml_packet(0x05, primers_xml),
    ]);
    let parsed = parse_bytes(&bytes).expect("parse primers");
    let primer: &PrimerRecord = parsed.primers.first().expect("one primer");
    let visible = primer.visible_binding_sites(parsed.primer_hybridization_params.as_ref());
    assert_eq!(visible.len(), 1);
    assert_eq!(visible[0].location_start_1based, 5);
    assert_eq!(visible[0].location_end_1based, 20);
}

#[cfg(feature = "gb-io")]
#[test]
fn visible_sites_prefer_regular_per_primer_without_losing_real_bindings() {
    // Invented packet: same primer name in separate records is intentional.
    let simplified = r#"<BindingSite location="5-20" boundStrand="0" simplified="1"/>"#;
    let regular = r#"<BindingSite location="5-20" boundStrand="0" meltingTemperature="55"/>"#;
    let other = r#"<BindingSite location="30-40" boundStrand="0" simplified="1"/>"#;
    let hidden = r#"<BindingSite location="30-40" boundStrand="0" meltingTemperature="20"/>"#;
    let reverse = r#"<BindingSite location="5-20" boundStrand="1"/>"#;
    for (first, last) in [(simplified, regular), (regular, simplified)] {
        let xml = format!(
            r#"<Primers><HybridizationParams minMeltingTemperature="40"/>
            <Primer name="p1">{first}{other}{hidden}{last}{regular}{reverse}</Primer>
            <Primer name="p1">{simplified}</Primer></Primers>"#
        );
        let parsed = parse_bytes(&assemble(&[
            cookie(),
            dna(&"A".repeat(80), false),
            xml_packet(0x05, &xml),
        ]))
        .unwrap();
        let sites =
            parsed.primers[0].visible_binding_sites(parsed.primer_hybridization_params.as_ref());
        assert_eq!(sites.len(), 3);
        assert!(!sites[0].simplified);
        assert_eq!(sites[0].melting_temperature_c, Some(55.0));
        assert!(
            sites[1].simplified,
            "a hidden regular copy cannot replace a visible site"
        );
        let seq = gb_io::seq::Seq::try_from(&parsed).unwrap();
        let locations: Vec<_> = seq
            .features
            .iter()
            .map(|feature| {
                assert_eq!(feature.kind.as_ref(), "primer_bind");
                assert_eq!(feature.qualifier_values("label").next(), Some("p1"));
                feature.location.to_gb_format()
            })
            .collect();
        assert_eq!(locations, ["6..21", "31..41", "complement(6..21)", "6..21"]);
    }
}

#[cfg(feature = "gb-io")]
#[test]
fn writer_adapter_refuses_incompatible_molecule_type_even_for_dna_like_text() {
    let mut seq = gb_io::seq::Seq::empty();
    seq.seq = b"ACGTACGT".to_vec();
    for label in ["RNA", "mRNA", "protein", "ssDNA", "unknown"] {
        seq.molecule_type = Some(label.into());
        assert!(
            matches!(
                snapgene_reader::SnapGeneFile::try_from(&seq),
                Err(SnapGeneError::InvalidExport { .. })
            ),
            "accepted explicitly incompatible molecule type {label}"
        );
    }
    for label in [
        None,
        Some("DNA"),
        Some("dsDNA"),
        Some("double-stranded DNA"),
    ] {
        seq.molecule_type = label.map(str::to_owned);
        let record = snapgene_reader::SnapGeneFile::try_from(&seq).unwrap();
        let decoded = parse_bytes(&write_bytes(&record).unwrap()).unwrap();
        assert_eq!(decoded.dna.sequence, "ACGTACGT");
    }
}

#[cfg(feature = "gb-io")]
#[test]
fn writer_adapter_encodes_double_stranded_linear_and_circular_dna() {
    use snapgene_reader::SequenceTopology;

    let mut seq = gb_io::seq::Seq::empty();
    seq.seq = b"ACGTACGT".to_vec();
    seq.molecule_type = Some("DNA".into());
    for (topology, flags, expected_topology) in [
        (gb_io::seq::Topology::Linear, 0x02, SequenceTopology::Linear),
        (
            gb_io::seq::Topology::Circular,
            0x03,
            SequenceTopology::Circular,
        ),
    ] {
        seq.topology = topology;
        let record = snapgene_reader::SnapGeneFile::try_from(&seq).unwrap();
        let decoded = parse_bytes(&write_bytes(&record).unwrap()).unwrap();
        assert_eq!(decoded.dna.flags, flags);
        assert_eq!(decoded.dna.topology, expected_topology);
        assert_eq!(decoded.dna.sequence, "ACGTACGT");
    }
}

#[cfg(feature = "gb-io")]
#[test]
fn test_fixture_adapter_parity_core_fields() {
    let parsed = parse_bytes(include_bytes!("data/toy.small.dna")).expect("parse fixture");
    let seq = gb_io::seq::Seq::try_from(&parsed).expect("adapt fixture");
    assert_eq!(seq.seq.len(), 120);
    assert_eq!(seq.topology, gb_io::seq::Topology::Linear);
    assert!(
        seq.features
            .iter()
            .any(|feature| feature.kind.to_string().eq_ignore_ascii_case("gene"))
    );
    assert!(
        seq.features
            .iter()
            .flat_map(|feature| feature.qualifier_values("gene"))
            .any(|value| value == "toyA")
    );
    assert!(
        seq.features
            .iter()
            .flat_map(|feature| feature.qualifier_values("gene"))
            .any(|value| value == "toyB")
    );
}
