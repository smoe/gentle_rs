//! Read-only comparison of local EPDnew starts with an exact, rechecked project anchor.

use super::*;
use PromoterComparisonBlocker as Block;
use gentle_protocol::genomic_regions::GenomicRegionStrand;
use gentle_protocol::tss_workspace::{TssInventoryReport, TssInventoryRequest};
use std::path::Path;

// Exact source identities in assets/genomes.json, not assembly-name heuristics.
const ENSEMBL_113: &str = "https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz";
const ENSEMBL_116: &str = "https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz";
// Recorded before the catalog correction in b938eccc. Never a download target.
const ENSEMBL_116_LEGACY: &str = "https://ftp.ensembl.org/pub/release-116/vertebrates/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz";
const REFSEQ_P14: &str = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz";

// Primary chromosomes only. UCSC hg38.chromAlias.txt, pinned in the EPD P0 audit.
const PRIMARY: [(&str, &str, &str); 24] = [
    ("chr1", "1", "NC_000001.11"),
    ("chr2", "2", "NC_000002.12"),
    ("chr3", "3", "NC_000003.12"),
    ("chr4", "4", "NC_000004.12"),
    ("chr5", "5", "NC_000005.10"),
    ("chr6", "6", "NC_000006.12"),
    ("chr7", "7", "NC_000007.14"),
    ("chr8", "8", "NC_000008.11"),
    ("chr9", "9", "NC_000009.12"),
    ("chr10", "10", "NC_000010.11"),
    ("chr11", "11", "NC_000011.10"),
    ("chr12", "12", "NC_000012.12"),
    ("chr13", "13", "NC_000013.11"),
    ("chr14", "14", "NC_000014.9"),
    ("chr15", "15", "NC_000015.10"),
    ("chr16", "16", "NC_000016.10"),
    ("chr17", "17", "NC_000017.11"),
    ("chr18", "18", "NC_000018.10"),
    ("chr19", "19", "NC_000019.10"),
    ("chr20", "20", "NC_000020.11"),
    ("chr21", "21", "NC_000021.9"),
    ("chr22", "22", "NC_000022.11"),
    ("chrX", "X", "NC_000023.11"),
    ("chrY", "Y", "NC_000024.10"),
];

fn chromosome_ids(source: &str, chromosome: &str) -> Option<(&'static str, &'static str)> {
    PRIMARY.iter().copied().find_map(|(epd, ensembl, refseq)| {
        let expected = match source {
            ENSEMBL_113 | ENSEMBL_116 => ensembl,
            REFSEQ_P14 => refseq,
            _ => return None,
        };
        (chromosome == expected).then_some((epd, refseq))
    })
}

/// Bind an EPD projection without requiring a gene query or inspecting starts.
pub(in crate::engine) fn bind_epd_locus(
    engine: &GentleEngine,
    seq_id: &str,
    prepared_manifest_path: &str,
    warnings: &mut Vec<String>,
) -> Result<PromoterLocusBinding, (Block, String)> {
    let dna = engine
        .state
        .sequences
        .get(seq_id)
        .filter(|dna| !dna.is_circular() && (1..=20_000_000).contains(&dna.len()))
        .ok_or_else(|| {
            (
                Block::LocusUnavailable,
                "Expected a loaded linear locus up to 20 Mb".into(),
            )
        })?;
    let unverified = || {
        (
            Block::AnchorUnverified,
            "Expected a verified extraction with interval, orientation, source and checksum"
                .to_string(),
        )
    };
    // The summary reader may skip malformed entries. Require agreement with
    // the latest typed extraction before using the inventory's projection.
    let extraction = engine
        .latest_genome_extraction_provenance_for_seq(seq_id)
        .ok_or_else(unverified)?;
    let anchor = engine
        .sequence_genome_anchor_summary(seq_id)
        .map_err(|_| unverified())?;
    let strand = anchor
        .strand
        .filter(|s| matches!(s, '+' | '-'))
        .ok_or_else(unverified)?;
    if anchor.anchor_verified != Some(true)
        || extraction.anchor_verified != Some(true)
        || anchor.genome_id.is_empty()
        || extraction.genome_id != anchor.genome_id
        || extraction.chromosome.as_ref() != Some(&anchor.chromosome)
        || extraction.start_1based != Some(anchor.start_1based)
        || extraction.end_1based != Some(anchor.end_1based)
        || extraction.anchor_strand != Some(strand)
        || anchor.start_1based == 0
        || anchor.end_1based > u32::MAX as usize
        || anchor.end_1based.checked_sub(anchor.start_1based) != Some(dna.len() - 1)
    {
        return Err(unverified());
    }
    let source = extraction.sequence_source.ok_or_else(unverified)?;
    let checksum = extraction
        .sequence_sha1
        .filter(|s| s.len() == 40 && s.bytes().all(|b| b.is_ascii_hexdigit()))
        .ok_or_else(unverified)?;
    // The first URL identifies the reviewed chromosome mapping. The old
    // spelling is interchangeable only for this exact human catalog entry.
    let allowed_sources: &[&str] = match (anchor.genome_id.as_str(), source.as_str()) {
        ("Human GRCh38 Ensembl 116", ENSEMBL_116 | ENSEMBL_116_LEGACY) => {
            &[ENSEMBL_116, ENSEMBL_116_LEGACY]
        }
        _ => &[source.as_str()],
    };
    let (epd, refseq) =
        chromosome_ids(allowed_sources[0], &anchor.chromosome).ok_or_else(|| {
            (
                Block::UnsupportedReference,
                "No reviewed hg38 primary-chromosome mapping for this source and contig".into(),
            )
        })?;
    let (forward, prepared_source) = crate::genomes::read_bound_prepared_interval(
        Path::new(prepared_manifest_path),
        &anchor.genome_id,
        allowed_sources,
        &checksum,
        &anchor.chromosome,
        anchor.start_1based,
        anchor.end_1based,
    )
    .map_err(|e| (Block::PreparedReferenceMismatch, e))?;
    let reversed;
    let oriented = if strand == '-' {
        reversed = GentleEngine::reverse_complement(&forward);
        reversed.as_bytes()
    } else {
        forward.as_bytes()
    };
    if !forward.bytes().all(|b| b"ACGTN".contains(&b))
        || !dna.forward_bytes().eq_ignore_ascii_case(oriented)
    {
        return Err((
            Block::SequenceMismatch,
            "Current sequence differs from the prepared interval or contains unsupported bases"
                .into(),
        ));
    }
    if prepared_source != source {
        warnings.push(format!(
            "Human GRCh38 Ensembl 116 legacy FASTA URL: extraction {source}; prepared manifest {prepared_source}. Recorded SHA-1 and locus sequence match."
        ));
    }
    Ok(PromoterLocusBinding {
        genome_id: anchor.genome_id,
        sequence_source: source,
        prepared_sequence_sha1: checksum,
        forward_interval_sha256: sha256_prefixed_str(&forward),
        chromosome: anchor.chromosome,
        epd_contig: epd.into(),
        refseq_contig: refseq.into(),
        start_1based: anchor.start_1based,
        end_1based: anchor.end_1based,
        anchor_strand: strand,
    })
}

fn compare_hit(
    hit: &PromoterReferenceHit,
    binding: &PromoterLocusBinding,
    inventory: &TssInventoryReport,
) -> PromoterLocusRow {
    let mut row = PromoterLocusRow {
        promoter_id: hit.promoter_id.clone(),
        tss_local_0based: None,
        status: PromoterLocusStatus::DifferentContig,
        offsets: vec![],
    };
    if hit.contig != binding.epd_contig {
        return row;
    }
    if !(binding.start_1based..=binding.end_1based).contains(&hit.tss_1based) {
        row.status = PromoterLocusStatus::OutsideLocus;
        return row;
    }
    row.tss_local_0based = Some(if binding.anchor_strand == '-' {
        binding.end_1based - hit.tss_1based
    } else {
        hit.tss_1based - binding.start_1based
    });
    for start in &inventory.rows {
        // The inventory has already applied the anchor orientation once.
        let genomic = &start.genomic_tss;
        let delta = hit.tss_0based as i64 - genomic.start_0based as i64;
        let offset_bp = match (hit.strand, &genomic.strand) {
            ('+', GenomicRegionStrand::Plus) => delta,
            ('-', GenomicRegionStrand::Minus) => -delta,
            _ => continue,
        };
        row.offsets.push(PromoterStartOffset {
            tss_id: start.tss_id.clone(),
            annotated_tss_1based: genomic.start_0based + 1,
            offset_bp,
        });
    }
    row.status = if inventory.rows.is_empty() {
        PromoterLocusStatus::NoExactStarts
    } else if row.offsets.is_empty() {
        PromoterLocusStatus::NoSameStrandStart
    } else {
        PromoterLocusStatus::Compared
    };
    row
}

pub(super) fn compare(
    engine: &GentleEngine,
    request: &PromoterLocusRequest,
    hits: &[PromoterReferenceHit],
    query_files_verified: bool,
    warnings: &mut Vec<String>,
) -> PromoterLocusComparison {
    let unavailable = |reason, detail| PromoterLocusComparison::Unavailable { reason, detail };
    if !query_files_verified {
        return unavailable(
            Block::UnverifiedQueryFiles,
            "Pin the query files by hash and row count before comparing".into(),
        );
    }
    if hits.is_empty() {
        return unavailable(Block::NoReferenceHits, "No EPD entries to compare".into());
    }
    let binding = match bind_epd_locus(
        engine,
        &request.seq_id,
        &request.prepared_manifest_path,
        warnings,
    ) {
        Ok(binding) => binding,
        Err((reason, detail)) => return unavailable(reason, detail),
    };
    let inventory = match engine.inspect_tss_inventory(&TssInventoryRequest {
        seq_id: request.seq_id.clone(),
        gene_query: request.gene_query.clone(),
        collection_id: "epd_comparison".into(),
        upstream_bp: 0,
        downstream_bp: 0,
    }) {
        Ok(inventory) => inventory,
        Err(error) => return unavailable(Block::InventoryUnavailable, error.message),
    };
    if hits.len().saturating_mul(inventory.rows.len()) > 65_536 {
        return unavailable(
            Block::ComparisonLimit,
            "More than 65,536 candidate pairs; narrow the EPD lookup or locus gene query".into(),
        );
    }
    let rows = hits
        .iter()
        .map(|hit| compare_hit(hit, &binding, &inventory))
        .collect();
    PromoterLocusComparison::Evaluated {
        binding: Box::new(binding),
        inventory: Box::new(inventory),
        rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn promoter_reference_locus_contigs_are_source_and_version_specific() {
        for (epd, name, accession) in PRIMARY {
            for source in [ENSEMBL_113, ENSEMBL_116] {
                assert_eq!(chromosome_ids(source, name), Some((epd, accession)));
                assert_eq!(chromosome_ids(source, accession), None);
            }
            assert_eq!(
                chromosome_ids(REFSEQ_P14, accession),
                Some((epd, accession))
            );
            assert_eq!(chromosome_ids(REFSEQ_P14, name), None);
        }
        assert_eq!(chromosome_ids(REFSEQ_P14, "NC_000001.10"), None);
        assert_eq!(chromosome_ids(REFSEQ_P14, "NC_000001"), None);
        assert_eq!(chromosome_ids("hg38", "1"), None);
    }

    #[test]
    #[ignore = "requires the P0 UCSC hg38.chromAlias.txt in GENTLE_TEST_EPD_006_DIR"]
    fn promoter_reference_locus_p0_chromosomes() {
        let directory = std::env::var("GENTLE_TEST_EPD_006_DIR").unwrap();
        assert!(!directory.trim().is_empty());
        let table =
            std::fs::read_to_string(Path::new(&directory).join("hg38.chromAlias.txt")).unwrap();
        assert_eq!(
            sha256_prefixed_str(&table),
            "sha256:17b722eba14273aa36b9b490762f9ef079af298f0fadf9669623fbf96493c802"
        );
        let mut seen = BTreeSet::new();
        for (epd, name, accession) in PRIMARY {
            assert!(seen.insert(epd));
            let mut rows = table
                .lines()
                .filter(|line| line.split('\t').next() == Some(epd));
            let fields: Vec<_> = rows.next().unwrap().split('\t').collect();
            assert!(rows.next().is_none());
            assert!(
                fields.contains(&name) && fields.contains(&accession),
                "{epd}"
            );
        }
    }
}
