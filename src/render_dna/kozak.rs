//! Read-only map geometry for local DNA context at annotated CDS starts.

use crate::{
    dna_display::DnaDisplay,
    dna_sequence::DNAsequence,
    feature_location::{exact_feature_location_snapshot, flat_compound_location_view},
};
use eframe::egui::Color32;
use gb_io::seq::Feature;
use gentle_protocol::{FeatureLocationCompoundKind, FeatureLocationEditStrand};
use std::sync::RwLock;

const UPSTREAM_BP: usize = 6;
const CODING_BP: usize = 4;
pub(crate) const MARKER_COLOR: Color32 = Color32::from_rgb(11, 138, 155);

/// A half-open context span and its CDS 5-prime boundary in local DNA coordinates.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct KozakStart {
    pub context_start: usize,
    pub context_end: usize,
    pub entry_boundary: usize,
    pub reverse: bool,
}

fn annotated_start(feature: &Feature, reference: &[u8], circular: bool) -> Option<KozakStart> {
    if !feature.kind.as_ref().eq_ignore_ascii_case("CDS")
        || !feature.qualifiers.iter().all(|(key, value)| {
            let integer = || value.as_deref()?.trim().parse::<u8>().ok();
            match key.as_ref() {
                "codon_start" => integer() == Some(1),
                "phase" => integer() == Some(0),
                "partial" | "5_partial" | "pseudo" | "pseudogene" => false,
                _ => true,
            }
        })
    {
        return None;
    }
    let entry = if let Ok(simple) = exact_feature_location_snapshot(feature) {
        simple
    } else {
        let view =
            flat_compound_location_view(&feature.location, reference.len(), circular).ok()?;
        if view.container_kind != FeatureLocationCompoundKind::Join {
            return None;
        }
        view.segments
            .into_iter()
            .find(|segment| segment.biological_segment_number == 1)?
            .snapshot
    };
    let start = entry.start_0based;
    let end = entry.end_0based_exclusive;
    if end > reference.len() || end - start < 3 {
        return None;
    }
    // Keep the marker local: neither the start triplet nor its coding arm crosses a splice.
    match entry.strand {
        FeatureLocationEditStrand::Forward
            if reference[start..start + 3].eq_ignore_ascii_case(b"ATG") =>
        {
            Some(KozakStart {
                context_start: start.saturating_sub(UPSTREAM_BP),
                context_end: end.min(start.saturating_add(CODING_BP)),
                entry_boundary: start,
                reverse: false,
            })
        }
        FeatureLocationEditStrand::Reverse
            if reference[end - 3..end].eq_ignore_ascii_case(b"CAT") =>
        {
            Some(KozakStart {
                context_start: start.max(end.saturating_sub(CODING_BP)),
                context_end: reference.len().min(end.saturating_add(UPSTREAM_BP)),
                entry_boundary: end,
                reverse: true,
            })
        }
        _ => None,
    }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct KozakStartCache {
    key: Option<(u64, usize, bool)>,
    starts: Vec<KozakStart>,
}

impl KozakStartCache {
    pub(crate) fn refresh(
        &mut self,
        dna: &RwLock<DNAsequence>,
        display: &RwLock<DnaDisplay>,
    ) -> bool {
        if !display
            .read()
            .is_ok_and(|display| display.show_kozak_context())
        {
            return false;
        }
        let Ok(dna) = dna.read() else {
            return false;
        };
        if dna.is_protein_sequence() {
            return false;
        }
        let circular = dna.is_circular();
        let key = (dna.feature_generation(), dna.len(), circular);
        if self.key != Some(key) {
            self.starts.clear();
            self.starts.extend(
                dna.features()
                    .iter()
                    .filter_map(|feature| annotated_start(feature, dna.forward_bytes(), circular)),
            );
            self.starts.sort_unstable();
            self.starts.dedup();
            self.key = Some(key);
        }
        true
    }

    pub(crate) fn in_span(
        &self,
        start: usize,
        end: usize,
    ) -> impl Iterator<Item = KozakStart> + '_ {
        let earliest_start = start.saturating_sub(UPSTREAM_BP + CODING_BP - 1);
        let first = self
            .starts
            .partition_point(|site| site.context_start < earliest_start);
        self.starts[first..]
            .iter()
            .copied()
            .take_while(move |site| site.context_start < end)
            .filter(move |site| site.context_end > start)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gb_io::seq::{After, Before, Location};

    fn cds(location: Location) -> Feature {
        Feature {
            kind: "CDS".into(),
            location,
            qualifiers: vec![],
        }
    }

    #[test]
    fn kozak_context_follows_the_annotated_strand_and_clips_at_record_edges() {
        let sequence = b"CCCCCCatgCCCCCCCCCCCCCCCcatCCCCCC";
        let forward = cds(Location::simple_range(6, 14));
        let reverse = cds(Location::Complement(Box::new(Location::simple_range(
            20, 27,
        ))));
        assert_eq!(
            annotated_start(&forward, sequence, false),
            Some(KozakStart {
                context_start: 0,
                context_end: 10,
                entry_boundary: 6,
                reverse: false
            }),
        );
        assert_eq!(
            annotated_start(&reverse, sequence, false),
            Some(KozakStart {
                context_start: 23,
                context_end: 33,
                entry_boundary: 27,
                reverse: true
            }),
        );
        let at_origin = cds(Location::simple_range(0, 5));
        assert_eq!(
            annotated_start(&at_origin, b"ATGCCC", true),
            Some(KozakStart {
                context_start: 0,
                context_end: 4,
                entry_boundary: 0,
                reverse: false
            }),
        );
        let at_end = cds(Location::Complement(Box::new(Location::simple_range(0, 6))));
        assert_eq!(
            annotated_start(&at_end, b"CCCCAT", true),
            Some(KozakStart {
                context_start: 2,
                context_end: 6,
                entry_boundary: 6,
                reverse: true
            }),
        );
    }

    #[test]
    fn kozak_context_uses_the_first_join_segment_without_crossing_a_splice() {
        let sequence = b"CCCCCCATGCCCCCCCCCCCCCCCCATCCCCCC";
        let joined = cds(Location::Join(vec![
            Location::simple_range(6, 9),
            Location::simple_range(17, 22),
        ]));
        let joined_reverse = cds(Location::Complement(Box::new(Location::Join(vec![
            Location::simple_range(6, 9),
            Location::simple_range(24, 27),
        ]))));
        assert_eq!(
            annotated_start(&joined, sequence, false)
                .unwrap()
                .context_end,
            9
        );
        let reverse = annotated_start(&joined_reverse, sequence, false).unwrap();
        assert_eq!((reverse.entry_boundary, reverse.context_start), (27, 24));
        let split_triplet = cds(Location::Join(vec![
            Location::simple_range(0, 1),
            Location::simple_range(6, 8),
        ]));
        assert_eq!(
            annotated_start(&split_triplet, b"ACCCCCTGCCCCCC", false),
            None
        );
    }

    #[test]
    fn kozak_context_refuses_partial_noncanonical_or_unbound_starts() {
        let sequence = b"CCCCCCATGCCCCCC";
        let complete = cds(Location::simple_range(6, 15));
        let mut phased = complete.clone();
        phased.qualifiers = vec![
            ("codon_start".into(), Some("1".into())),
            ("phase".into(), Some("0".into())),
        ];
        assert!(annotated_start(&phased, sequence, false).is_some());
        for (key, value) in [
            ("codon_start", Some("2")),
            ("phase", Some("1")),
            ("phase", None),
            ("phase", Some("unknown")),
            ("5_partial", None),
            ("pseudo", None),
        ] {
            let mut invalid = phased.clone();
            invalid
                .qualifiers
                .push((key.into(), value.map(str::to_owned)));
            assert_eq!(
                annotated_start(&invalid, sequence, false),
                None,
                "{key}={value:?}"
            );
        }
        let mut gene = complete;
        gene.kind = "gene".into();
        assert_eq!(annotated_start(&gene, sequence, false), None);
        for location in [
            Location::Range((6, Before(true)), (15, After(false))),
            Location::simple_range(6, 16),
            Location::simple_range(5, 15),
            Location::Complement(Box::new(Location::Range(
                (0, Before(false)),
                (8, After(true)),
            ))),
        ] {
            assert_eq!(annotated_start(&cds(location), sequence, false), None);
        }
    }
}
