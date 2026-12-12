//! Read integer codon counts from a user-supplied GenScript HTML snapshot.

use super::{BTreeMap, EngineError, USAGE_SCHEMA, invalid, text};
use gentle_protocol::taxonomy::{
    CodonUsageProfile, GeneticCodeCompartment, HostCodon, TaxonomyGeneticCode, TaxonomyRecord,
};
use scraper::{ElementRef, Html, Selector};

const SOURCE: &str = "https://www.genscript.com/tools/codon-frequency-table";
const HEADER: [&str; 5] = [
    "Triplet",
    "Amino acid",
    "Fraction",
    "Frequency/ Thousand",
    "Number",
];

fn previous_element(element: ElementRef<'_>) -> Option<ElementRef<'_>> {
    let mut previous = element.prev_sibling();
    while let Some(node) = previous {
        if let Some(element) = ElementRef::wrap(node) {
            return Some(element);
        }
        previous = node.prev_sibling();
    }
    None
}

fn tokens(element: ElementRef<'_>) -> Vec<&str> {
    element.text().flat_map(str::split_whitespace).collect()
}

pub(super) fn profile(
    bytes: &[u8],
    snapshot_label: String,
    host: &TaxonomyRecord,
    compartment: GeneticCodeCompartment,
    code: &TaxonomyGeneticCode,
    mapping: &[HostCodon],
) -> Result<CodonUsageProfile, EngineError> {
    text(&snapshot_label, "GenScript snapshot label")?;
    let source = std::str::from_utf8(bytes)
        .map_err(|_| invalid("GenScript snapshot must be saved as UTF-8 HTML"))?;
    let html = Html::parse_document(source);
    let table_selector = Selector::parse("table").unwrap();
    let row_selector = Selector::parse("tr").unwrap();
    let mut tables = html.select(&table_selector).filter(|table| {
        table.select(&row_selector).next().is_some_and(|row| {
            row.child_elements()
                .map(|cell| tokens(cell).join(" "))
                .eq(HEADER.into_iter().cycle().take(2 * HEADER.len()))
        })
    });
    let table = tables
        .next()
        .ok_or_else(|| invalid("GenScript snapshot has no recognized codon-count table"))?;
    if tables.next().is_some() {
        return Err(invalid(
            "GenScript snapshot contains more than one codon-count table",
        ));
    }

    // The page puts the host/code label immediately before the table's wrapper.
    let label = table
        .parent()
        .and_then(ElementRef::wrap)
        .and_then(previous_element)
        .map(|element| tokens(element).join(" "))
        .ok_or_else(|| invalid("GenScript snapshot is missing the host and genetic-code label"))?;
    let (page_host, page_code) = label
        .strip_suffix(')')
        .and_then(|label| label.split_once(": (Genetic code: "))
        .ok_or_else(|| invalid("GenScript snapshot is missing the host and genetic-code label"))?;
    if page_host != host.scientific_name {
        return Err(invalid(format!(
            "GenScript snapshot host '{page_host}' does not match the resolved host '{}'",
            host.scientific_name
        )));
    }
    if compartment != GeneticCodeCompartment::Primary || page_code != "Standard" || code.id != 1 {
        return Err(invalid(
            "GenScript snapshots support only an exact primary code 1 match to the displayed Standard code; no code or compartment fallback is allowed",
        ));
    }

    let residues: BTreeMap<_, _> = mapping
        .iter()
        .map(|entry| (entry.codon.as_str(), entry.residue.as_str()))
        .collect();
    let mut counts = BTreeMap::new();
    for row in table.select(&row_selector).skip(1) {
        let cells = row.child_elements().map(tokens).collect::<Vec<_>>();
        if cells.len() != 2 * HEADER.len() {
            return Err(invalid(
                "GenScript table row does not contain two complete column groups",
            ));
        }
        for group in cells.chunks_exact(HEADER.len()) {
            let triplets = &group[0];
            if triplets.is_empty() || group.iter().any(|column| column.len() != triplets.len()) {
                return Err(invalid(
                    "GenScript table has misaligned triplet, residue or count columns",
                ));
            }
            for ((triplet, residue), number) in triplets.iter().zip(&group[1]).zip(&group[4]) {
                if residues.get(triplet).copied() != Some(*residue) {
                    return Err(invalid(
                        "GenScript triplet or residue does not match the resolved genetic code",
                    ));
                }
                let count = number
                    .bytes()
                    .all(|b| b.is_ascii_digit())
                    .then(|| number.parse::<u64>().ok())
                    .flatten()
                    .ok_or_else(|| {
                        invalid("GenScript Number column must contain unsigned integer counts")
                    })?;
                if counts.insert((*triplet).to_owned(), count).is_some() {
                    return Err(invalid("GenScript table contains duplicate triplets"));
                }
            }
        }
    }

    // The shared profile validator checks completeness, totals and missing families.
    Ok(CodonUsageProfile {
        schema: USAGE_SCHEMA.into(),
        tax_id: host.tax_id,
        compartment,
        genetic_code_id: code.id,
        source: SOURCE.into(),
        version: snapshot_label,
        derivation: "Integer counts from the Number columns of saved HTML; vendor CDS set and database release not established".into(),
        counts,
    })
}
