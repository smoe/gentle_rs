//! Bounded, read-only scadnano and cadnano-v2 inspection.
//!
//! The parser never assigns missing sequences or strand names. Conversion
//! losses are first-class report rows and topology is not a folding claim.

use crate::digest_utils::{canonical_json_string, sha256_prefixed_bytes, sha256_prefixed_str};
use gentle_protocol::nanostructure::*;
use serde::Serialize;
use serde_json::Value;
use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    fs::OpenOptions,
    io::Read,
    path::Path,
};

const MAX_BYTES: u64 = 16 * 1024 * 1024;
const LIMIT: &str = "Imported topology and sequences are design evidence only; they do not demonstrate folding, structural stability, assembly yield, or experimental safety.";

pub fn inspect(
    request: &NanostructureInspectionRequest,
) -> Result<NanostructureDesignReport, String> {
    let path = Path::new(&request.path);
    let bytes = read_bounded_file(path)
        .map_err(|e| format!("Could not read nanostructure file '{}': {e}", request.path))?;
    let root: Value =
        serde_json::from_slice(&bytes).map_err(|e| format!("Invalid nanostructure JSON: {e}"))?;
    let format = detect_format(&root, request.format)?;
    let mut report = match format {
        NanostructureSourceFormat::Scadnano => parse_scadnano(&root)?,
        NanostructureSourceFormat::CadnanoV2 => parse_cadnano_v2(&root)?,
    };
    report.source.path = request.path.clone();
    report.source.raw_sha256 = sha256_prefixed_bytes(&bytes);
    report.source.byte_length = bytes.len() as u64;
    finish_report(&mut report)?;
    Ok(report)
}

fn read_bounded_file(path: &Path) -> Result<Vec<u8>, String> {
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        // A FIFO swapped in for the checked path must not block open().
        options.custom_flags(libc::O_NONBLOCK);
    }
    let file = options.open(path).map_err(|e| e.to_string())?;
    let metadata = file.metadata().map_err(|e| e.to_string())?;
    if !metadata.is_file() {
        return Err("Nanostructure input must be a regular file".into());
    }
    if metadata.len() > MAX_BYTES {
        return Err(format!(
            "Nanostructure input exceeds the {MAX_BYTES}-byte limit"
        ));
    }
    let mut bytes = Vec::new();
    file.take(MAX_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| e.to_string())?;
    if bytes.len() as u64 > MAX_BYTES {
        return Err(format!(
            "Nanostructure input exceeds the {MAX_BYTES}-byte limit"
        ));
    }
    Ok(bytes)
}

fn detect_format(
    root: &Value,
    hint: NanostructureFormatHint,
) -> Result<NanostructureSourceFormat, String> {
    let obj = root
        .as_object()
        .ok_or("Nanostructure JSON root must be an object")?;
    let detected = if obj.contains_key("vstrands") {
        Some(NanostructureSourceFormat::CadnanoV2)
    } else if obj.contains_key("strands") && obj.contains_key("helices") {
        Some(NanostructureSourceFormat::Scadnano)
    } else {
        None
    };
    match hint {
        NanostructureFormatHint::Auto => {
            detected.ok_or_else(|| "Could not identify scadnano or cadnano-v2 JSON".into())
        }
        NanostructureFormatHint::Scadnano
            if detected == Some(NanostructureSourceFormat::CadnanoV2) =>
        {
            Err("Requested scadnano format but file has cadnano-v2 vstrands".into())
        }
        NanostructureFormatHint::CadnanoV2
            if detected == Some(NanostructureSourceFormat::Scadnano) =>
        {
            Err("Requested cadnano-v2 format but file has scadnano helices/strands".into())
        }
        NanostructureFormatHint::Scadnano => Ok(NanostructureSourceFormat::Scadnano),
        NanostructureFormatHint::CadnanoV2 => Ok(NanostructureSourceFormat::CadnanoV2),
    }
}

fn blank_report(format: NanostructureSourceFormat) -> NanostructureDesignReport {
    NanostructureDesignReport {
        schema: NANOSTRUCTURE_DESIGN_SCHEMA.into(),
        source: NanostructureSource {
            path: String::new(),
            format,
            declared_version: None,
            raw_sha256: String::new(),
            byte_length: 0,
        },
        coordinate_contract: Default::default(),
        grid: None,
        helices: vec![],
        strands: vec![],
        summary: NanostructureSummary {
            helix_count: 0,
            strand_count: 0,
            scaffold_count: 0,
            staple_count: 0,
            crossover_count: 0,
            insertion_count: 0,
            deletion_count: 0,
            assigned_sequence_count: 0,
        },
        semantic_sha256: String::new(),
        topology_sha256: String::new(),
        geometry_sha256: None,
        completeness: NanostructureCompleteness::Complete,
        losses: vec![],
        unsupported_features: vec![],
        warnings: vec![],
        interpretation_limit: LIMIT.into(),
    }
}

fn parse_scadnano(root: &Value) -> Result<NanostructureDesignReport, String> {
    let obj = root.as_object().ok_or("scadnano root must be an object")?;
    let mut out = blank_report(NanostructureSourceFormat::Scadnano);
    out.source.declared_version = obj
        .get("version")
        .and_then(Value::as_str)
        .map(str::to_owned);
    out.grid = obj.get("grid").and_then(Value::as_str).map(str::to_owned);
    let helices = obj
        .get("helices")
        .and_then(Value::as_array)
        .ok_or("scadnano helices must be an array")?;
    let mut ids = BTreeSet::new();
    for (ordinal, value) in helices.iter().enumerate() {
        let h = value
            .as_object()
            .ok_or_else(|| format!("helices[{ordinal}] must be an object"))?;
        let id = h
            .get("idx")
            .and_then(Value::as_i64)
            .unwrap_or(ordinal as i64);
        if !ids.insert(id) {
            return Err(format!("Duplicate scadnano helix id {id}"));
        }
        let grid_position = parse_pair(
            h.get("grid_position"),
            &format!("helices[{ordinal}].grid_position"),
        )?;
        out.helices.push(NanostructureHelix {
            helix_id: id,
            grid_position,
            min_offset_0based: i64::MAX,
            max_offset_0based_exclusive: 0,
        });
    }
    let strands = obj
        .get("strands")
        .and_then(Value::as_array)
        .ok_or("scadnano strands must be an array")?;
    for (ordinal, value) in strands.iter().enumerate() {
        let s = value
            .as_object()
            .ok_or_else(|| format!("strands[{ordinal}] must be an object"))?;
        let role = if s
            .get("is_scaffold")
            .and_then(Value::as_bool)
            .unwrap_or(false)
        {
            NanostructureStrandRole::Scaffold
        } else {
            NanostructureStrandRole::Staple
        };
        let domains = s
            .get("domains")
            .and_then(Value::as_array)
            .ok_or_else(|| format!("strands[{ordinal}].domains must be an array"))?;
        let mut parsed = Vec::new();
        let mut omitted_non_helix = false;
        let mut previous_supported_helix = None;
        let mut crossover_count = 0usize;
        for (di, domain) in domains.iter().enumerate() {
            let path = format!("strands[{ordinal}].domains[{di}]");
            let d = domain
                .as_object()
                .ok_or_else(|| format!("{path} must be an object"))?;
            if !d.contains_key("helix") {
                omitted_non_helix = true;
                previous_supported_helix = None;
                let (code, detail) = if let Some(length) = d.get("loopout").and_then(Value::as_i64)
                {
                    (
                        "unsupported_loopout_domain",
                        format!("Loopout of {length} nt remains only in the source file"),
                    )
                } else if let Some(length) = d
                    .get("extension_num_bases")
                    .or_else(|| d.get("extension"))
                    .and_then(Value::as_i64)
                {
                    (
                        "unsupported_extension_domain",
                        format!("Extension of {length} nt remains only in the source file"),
                    )
                } else {
                    (
                        "unsupported_non_helix_domain",
                        "Non-helix domain remains only in the source file".into(),
                    )
                };
                out.unsupported_features.push(NanostructureIssue {
                    code: code.into(),
                    path,
                    detail,
                });
                continue;
            }
            let helix = req_i64(d.get("helix"), &format!("{path}.helix"))?;
            if !ids.contains(&helix) {
                return Err(format!("{path} references missing helix {helix}"));
            }
            let start = req_i64(d.get("start"), &format!("{path}.start"))?;
            let end = req_i64(d.get("end"), &format!("{path}.end"))?;
            if start < 0 || end <= start {
                return Err(format!("{path} must have 0 <= start < end"));
            }
            let forward = d
                .get("forward")
                .and_then(Value::as_bool)
                .ok_or_else(|| format!("{path}.forward must be boolean"))?;
            let deletions = parse_i64_array(d.get("deletions"), &format!("{path}.deletions"))?;
            let insertions = parse_insertions(d.get("insertions"), &format!("{path}.insertions"))?;
            validate_indels(start, end, &deletions, &insertions, &path)?;
            update_helix(&mut out.helices, helix, start, end);
            if previous_supported_helix.is_some_and(|previous| previous != helix) {
                crossover_count = crossover_count
                    .checked_add(1)
                    .ok_or("Nanostructure strand has too many crossovers")?;
            }
            previous_supported_helix = Some(helix);
            parsed.push(NanostructureDomain {
                helix,
                forward,
                start_0based: start,
                end_0based_exclusive: end,
                deletions_0based: deletions,
                insertions,
            });
        }
        if parsed.is_empty() && !omitted_non_helix {
            return Err(format!("strands[{ordinal}] has no supported helix domains"));
        }
        let geometry_length = geometry_length(&parsed)?;
        let sequence = s.get("sequence").and_then(Value::as_str);
        let (state, sequence_length_nt, sequence_sha256) = sequence_state(sequence)?;
        if !omitted_non_helix
            && state == NanostructureSequenceState::Assigned
            && sequence_length_nt != Some(geometry_length)
        {
            return Err(format!(
                "strands[{ordinal}] assigned sequence length {:?} does not match geometry length {geometry_length}",
                sequence_length_nt
            ));
        }
        out.strands.push(NanostructureStrand {
            strand_id: String::new(),
            source_ordinal: ordinal,
            source_name: s.get("name").and_then(Value::as_str).map(str::to_owned),
            role,
            circular: s.get("circular").and_then(Value::as_bool).unwrap_or(false),
            geometry_length_nt: geometry_length,
            sequence_state: state,
            sequence_length_nt,
            sequence_sha256,
            crossover_count,
            domains_5prime_to_3prime: parsed,
        });
        for key in ["modification_5p", "modification_3p", "modifications_int"] {
            if s.contains_key(key) {
                out.unsupported_features.push(NanostructureIssue {
                    code: "unsupported_modification".into(),
                    path: format!("strands[{ordinal}].{key}"),
                    detail: "Chemical modifications are retained only in the source file".into(),
                });
            }
        }
    }
    if !out.unsupported_features.is_empty() {
        out.completeness = NanostructureCompleteness::PartialUnsupported;
    }
    Ok(out)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Node(i64, i64);
#[derive(Clone, Copy)]
struct Link {
    prev: Option<Node>,
    next: Option<Node>,
}
#[derive(Clone)]
struct Vstrand {
    num: i64,
    pos: [i64; 2],
    scaf: Vec<Link>,
    stap: Vec<Link>,
    skip: Vec<i64>,
    loop_: Vec<i64>,
}

fn parse_cadnano_v2(root: &Value) -> Result<NanostructureDesignReport, String> {
    let obj = root
        .as_object()
        .ok_or("cadnano-v2 root must be an object")?;
    let rows = obj
        .get("vstrands")
        .and_then(Value::as_array)
        .ok_or("cadnano-v2 vstrands must be an array")?;
    if rows.is_empty() {
        return Err("cadnano-v2 vstrands must not be empty".into());
    }
    let mut data = BTreeMap::new();
    for (ri, value) in rows.iter().enumerate() {
        let v = value
            .as_object()
            .ok_or_else(|| format!("vstrands[{ri}] must be an object"))?;
        let num = req_i64(v.get("num"), &format!("vstrands[{ri}].num"))?;
        if data.contains_key(&num) {
            return Err(format!("Duplicate cadnano helix num {num}"));
        }
        let scaf = parse_links(v.get("scaf"), &format!("vstrands[{ri}].scaf"))?;
        let stap = parse_links(v.get("stap"), &format!("vstrands[{ri}].stap"))?;
        let skip = parse_i64_array(v.get("skip"), &format!("vstrands[{ri}].skip"))?;
        let loop_ = parse_i64_array(v.get("loop"), &format!("vstrands[{ri}].loop"))?;
        let n = scaf.len();
        if n == 0 || stap.len() != n || skip.len() != n || loop_.len() != n {
            return Err(format!(
                "vstrands[{ri}] scaf/stap/skip/loop arrays must have the same non-zero length"
            ));
        }
        data.insert(
            num,
            Vstrand {
                num,
                // scadnano grid_position is [column, row], while cadnano-v2
                // stores the same lattice address as separate row/col fields.
                pos: [
                    req_i64(v.get("col"), "vstrand.col")?,
                    req_i64(v.get("row"), "vstrand.row")?,
                ],
                scaf,
                stap,
                skip,
                loop_,
            },
        );
    }
    let mut out = blank_report(NanostructureSourceFormat::CadnanoV2);
    out.losses.push(NanostructureIssue {
        code: "cadnano_v2_strand_names_unavailable".into(),
        path: "vstrands".into(),
        detail: "cadnano-v2 does not preserve scadnano strand names".into(),
    });
    out.losses.push(NanostructureIssue {
        code: "cadnano_v2_sequences_unavailable".into(),
        path: "vstrands".into(),
        detail: "cadnano-v2 topology does not preserve assigned strand sequences".into(),
    });
    out.helices = data
        .values()
        .map(|v| NanostructureHelix {
            helix_id: v.num,
            grid_position: Some(v.pos),
            min_offset_0based: i64::MAX,
            max_offset_0based_exclusive: 0,
        })
        .collect();
    for role in [
        NanostructureStrandRole::Scaffold,
        NanostructureStrandRole::Staple,
    ] {
        let links = collect_role_links(&data, role);
        validate_links(&links, role)?;
        for nodes in traverse_components(&links)? {
            let domains = nodes_to_domains(&nodes, &data, role, &mut out.warnings)?;
            for d in &domains {
                update_helix(
                    &mut out.helices,
                    d.helix,
                    d.start_0based,
                    d.end_0based_exclusive,
                );
            }
            let circular = nodes.last().and_then(|n| links.get(n)).and_then(|l| l.next)
                == nodes.first().copied();
            let geometry_length = geometry_length(&domains)?;
            let ordinal = out.strands.len();
            out.strands.push(NanostructureStrand {
                strand_id: String::new(),
                source_ordinal: ordinal,
                source_name: None,
                role,
                circular,
                geometry_length_nt: geometry_length,
                sequence_state: NanostructureSequenceState::Unassigned,
                sequence_length_nt: None,
                sequence_sha256: None,
                // Keep the source strand's linear 5′→3′ domain transitions; the
                // closing edge of a cadnano cycle is not an extra source domain.
                crossover_count: domains.len().saturating_sub(1),
                domains_5prime_to_3prime: domains,
            });
        }
    }
    if out.strands.is_empty() {
        return Err("cadnano-v2 file contains no scaffold or staple topology".into());
    }
    Ok(out)
}

fn collect_role_links(
    data: &BTreeMap<i64, Vstrand>,
    role: NanostructureStrandRole,
) -> BTreeMap<Node, Link> {
    let mut out = BTreeMap::new();
    for v in data.values() {
        let xs = if role == NanostructureStrandRole::Scaffold {
            &v.scaf
        } else {
            &v.stap
        };
        for (i, l) in xs.iter().enumerate() {
            if l.prev.is_some() || l.next.is_some() {
                out.insert(Node(v.num, i as i64), *l);
            }
        }
    }
    out
}
fn validate_links(
    links: &BTreeMap<Node, Link>,
    role: NanostructureStrandRole,
) -> Result<(), String> {
    for (node, link) in links {
        if let Some(next) = link.next {
            let target = links.get(&next).ok_or_else(|| {
                format!("{role:?} node {node:?} points to missing next node {next:?}")
            })?;
            if target.prev != Some(*node) {
                return Err(format!(
                    "{role:?} topology has non-reciprocal link {node:?} -> {next:?}"
                ));
            }
        }
        if let Some(prev) = link.prev {
            let target = links.get(&prev).ok_or_else(|| {
                format!("{role:?} node {node:?} points to missing previous node {prev:?}")
            })?;
            if target.next != Some(*node) {
                return Err(format!(
                    "{role:?} topology has non-reciprocal previous link {prev:?} -> {node:?}"
                ));
            }
        }
    }
    Ok(())
}
fn traverse_components(links: &BTreeMap<Node, Link>) -> Result<Vec<Vec<Node>>, String> {
    let mut starts: Vec<Node> = links
        .iter()
        .filter_map(|(n, l)| l.prev.is_none().then_some(*n))
        .collect();
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for start in starts.drain(..).chain(links.keys().copied()) {
        if seen.contains(&start) {
            continue;
        }
        let mut path = Vec::new();
        let mut cur = start;
        loop {
            if !seen.insert(cur) {
                if cur != start {
                    return Err("cadnano topology components merge unexpectedly".into());
                }
                break;
            }
            path.push(cur);
            match links[&cur].next {
                Some(next) => cur = next,
                None => break,
            }
        }
        out.push(path);
    }
    Ok(out)
}
fn nodes_to_domains(
    nodes: &[Node],
    data: &BTreeMap<i64, Vstrand>,
    role: NanostructureStrandRole,
    warnings: &mut Vec<NanostructureIssue>,
) -> Result<Vec<NanostructureDomain>, String> {
    let mut groups: Vec<Vec<Node>> = Vec::new();
    for &node in nodes {
        if let Some(g) = groups.last_mut() {
            let prev = *g.last().unwrap();
            let diff = node.1 - prev.1;
            if node.0 == prev.0
                && (diff == 1 || diff == -1)
                && (g.len() < 2 || diff == g[g.len() - 1].1 - g[g.len() - 2].1)
            {
                g.push(node);
                continue;
            }
        }
        groups.push(vec![node]);
    }
    let mut out = Vec::new();
    for g in groups {
        let helix = g[0].0;
        let first = g[0].1;
        let last = g[g.len() - 1].1;
        let forward = if g.len() > 1 {
            last > first
        } else {
            warnings.push(NanostructureIssue{code:"single_base_direction_inferred".into(),path:format!("vstrands[{helix}][{first}]"),detail:"Direction of a one-base cadnano segment was inferred from helix parity and strand role".into()});
            (helix % 2 == 0) == (role == NanostructureStrandRole::Scaffold)
        };
        let start = first.min(last);
        let end = first
            .max(last)
            .checked_add(1)
            .ok_or("cadnano domain endpoint exceeds the supported integer range")?;
        let v = &data[&helix];
        let mut deletions = Vec::new();
        let mut insertions = Vec::new();
        for off in start..end {
            let i = off as usize;
            if v.skip[i] < 0 {
                deletions.push(off)
            }
            if v.loop_[i] > 0 {
                insertions.push(NanostructureInsertion {
                    offset_0based: off,
                    length: v.loop_[i],
                })
            }
        }
        out.push(NanostructureDomain {
            helix,
            forward,
            start_0based: start,
            end_0based_exclusive: end,
            deletions_0based: deletions,
            insertions,
        });
    }
    Ok(out)
}

fn parse_links(value: Option<&Value>, path: &str) -> Result<Vec<Link>, String> {
    value
        .and_then(Value::as_array)
        .ok_or_else(|| format!("{path} must be an array"))?
        .iter()
        .enumerate()
        .map(|(i, x)| {
            let a = x
                .as_array()
                .ok_or_else(|| format!("{path}[{i}] must be a 4-value array"))?;
            if a.len() != 4 {
                return Err(format!("{path}[{i}] must have four integers"));
            }
            let q: Vec<i64> = a
                .iter()
                .map(|v| {
                    v.as_i64()
                        .ok_or_else(|| format!("{path}[{i}] contains a non-integer"))
                })
                .collect::<Result<_, _>>()?;
            Ok(Link {
                prev: node_ref(q[0], q[1], path)?,
                next: node_ref(q[2], q[3], path)?,
            })
        })
        .collect()
}
fn node_ref(h: i64, o: i64, path: &str) -> Result<Option<Node>, String> {
    if h == -1 && o == -1 {
        Ok(None)
    } else if h >= 0 && o >= 0 {
        Ok(Some(Node(h, o)))
    } else {
        Err(format!(
            "{path} uses a partially missing node reference [{h},{o}]"
        ))
    }
}
fn parse_pair(value: Option<&Value>, path: &str) -> Result<Option<[i64; 2]>, String> {
    match value {
        None => Ok(None),
        Some(v) => {
            let a = v
                .as_array()
                .ok_or_else(|| format!("{path} must be a two-integer array"))?;
            if a.len() != 2 {
                return Err(format!("{path} must have two integers"));
            }
            Ok(Some([req_i64(a.first(), path)?, req_i64(a.get(1), path)?]))
        }
    }
}
fn req_i64(v: Option<&Value>, path: &str) -> Result<i64, String> {
    v.and_then(Value::as_i64)
        .ok_or_else(|| format!("{path} must be an integer"))
}
fn parse_i64_array(v: Option<&Value>, path: &str) -> Result<Vec<i64>, String> {
    match v {
        None => Ok(vec![]),
        Some(x) => x
            .as_array()
            .ok_or_else(|| format!("{path} must be an array"))?
            .iter()
            .map(|n| {
                n.as_i64()
                    .ok_or_else(|| format!("{path} contains a non-integer"))
            })
            .collect(),
    }
}
fn parse_insertions(v: Option<&Value>, path: &str) -> Result<Vec<NanostructureInsertion>, String> {
    match v {
        None => Ok(vec![]),
        Some(x) => x
            .as_array()
            .ok_or_else(|| format!("{path} must be an array"))?
            .iter()
            .enumerate()
            .map(|(i, row)| {
                let a = row
                    .as_array()
                    .ok_or_else(|| format!("{path}[{i}] must be [offset,length]"))?;
                if a.len() != 2 {
                    return Err(format!("{path}[{i}] must be [offset,length]"));
                }
                Ok(NanostructureInsertion {
                    offset_0based: req_i64(a.first(), path)?,
                    length: req_i64(a.get(1), path)?,
                })
            })
            .collect(),
    }
}
fn validate_indels(
    start: i64,
    end: i64,
    dels: &[i64],
    ins: &[NanostructureInsertion],
    path: &str,
) -> Result<(), String> {
    if dels.iter().any(|x| *x < start || *x >= end) {
        return Err(format!("{path} deletion lies outside domain"));
    }
    if ins
        .iter()
        .any(|x| x.offset_0based < start || x.offset_0based >= end || x.length <= 0)
    {
        return Err(format!(
            "{path} insertion lies outside domain or is non-positive"
        ));
    }
    Ok(())
}
fn geometry_length(ds: &[NanostructureDomain]) -> Result<usize, String> {
    let mut strand_length = 0usize;
    for (ordinal, d) in ds.iter().enumerate() {
        let span_i64 = d
            .end_0based_exclusive
            .checked_sub(d.start_0based)
            .ok_or_else(|| format!("Domain {ordinal} coordinate span overflows"))?;
        let span = usize::try_from(span_i64)
            .map_err(|_| format!("Domain {ordinal} has an invalid coordinate span"))?;
        let retained = span.checked_sub(d.deletions_0based.len()).ok_or_else(|| {
            format!("Domain {ordinal} contains more deletions than lattice bases")
        })?;
        let insertion_length = d.insertions.iter().try_fold(0usize, |total, insertion| {
            let length = usize::try_from(insertion.length)
                .map_err(|_| format!("Domain {ordinal} has an invalid insertion length"))?;
            total
                .checked_add(length)
                .ok_or_else(|| format!("Domain {ordinal} insertion lengths overflow"))
        })?;
        let domain_length = retained
            .checked_add(insertion_length)
            .ok_or_else(|| format!("Domain {ordinal} geometry length overflows"))?;
        strand_length = strand_length
            .checked_add(domain_length)
            .ok_or("Nanostructure strand geometry length overflows")?;
    }
    Ok(strand_length)
}
fn sequence_state(
    seq: Option<&str>,
) -> Result<(NanostructureSequenceState, Option<usize>, Option<String>), String> {
    match seq {
        None => Ok((NanostructureSequenceState::Unassigned, None, None)),
        Some(raw) => {
            let s = raw.trim().to_ascii_uppercase();
            if s.chars()
                .any(|c| c.is_whitespace() || !matches!(c, 'A' | 'C' | 'G' | 'T' | 'N' | '?'))
            {
                return Err(
                    "Assigned nanostructure sequence contains unsupported characters".into(),
                );
            }
            let state = if s.chars().all(|c| matches!(c, 'A' | 'C' | 'G' | 'T')) {
                NanostructureSequenceState::Assigned
            } else {
                NanostructureSequenceState::Partial
            };
            Ok((state, Some(s.len()), Some(sha256_prefixed_str(&s))))
        }
    }
}
fn update_helix(hs: &mut [NanostructureHelix], id: i64, start: i64, end: i64) {
    if let Some(h) = hs.iter_mut().find(|h| h.helix_id == id) {
        h.min_offset_0based = h.min_offset_0based.min(start);
        h.max_offset_0based_exclusive = h.max_offset_0based_exclusive.max(end)
    }
}

#[derive(Serialize)]
struct Semantic<'a> {
    grid: &'a Option<String>,
    helices: &'a [NanostructureHelix],
    strands: &'a [NanostructureStrand],
    losses: &'a [NanostructureIssue],
    unsupported: &'a [NanostructureIssue],
}
#[derive(Debug, Serialize, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct GeoDomain {
    helix: i64,
    forward: bool,
    start: i64,
    end: i64,
    deletions: Vec<i64>,
    insertions: Vec<(i64, i64)>,
}
#[derive(Debug, Serialize, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct GeoStrand {
    role: NanostructureStrandRole,
    circular: bool,
    domains: Vec<GeoDomain>,
}

fn minimal_rotation_index<T: Ord>(values: &[T]) -> usize {
    let mut best = 0;
    for candidate in 1..values.len() {
        for offset in 0..values.len() {
            let candidate_value = &values[(candidate + offset) % values.len()];
            let best_value = &values[(best + offset) % values.len()];
            match candidate_value.cmp(best_value) {
                std::cmp::Ordering::Less => {
                    best = candidate;
                    break;
                }
                std::cmp::Ordering::Greater => break,
                std::cmp::Ordering::Equal => {}
            }
        }
    }
    best
}

fn canonical_geo_strand(s: &NanostructureStrand) -> GeoStrand {
    let mut domains: Vec<GeoDomain> = s
        .domains_5prime_to_3prime
        .iter()
        .map(|d| GeoDomain {
            helix: d.helix,
            forward: d.forward,
            start: d.start_0based,
            end: d.end_0based_exclusive,
            deletions: d.deletions_0based.clone(),
            insertions: d
                .insertions
                .iter()
                .map(|i| (i.offset_0based, i.length))
                .collect(),
        })
        .collect();
    if s.circular && !domains.is_empty() {
        let rotation = minimal_rotation_index(&domains);
        domains.rotate_left(rotation);
    }
    GeoStrand {
        role: s.role,
        circular: s.circular,
        domains,
    }
}
fn finish_report(out: &mut NanostructureDesignReport) -> Result<(), String> {
    for h in &mut out.helices {
        if h.min_offset_0based == i64::MAX {
            h.min_offset_0based = 0;
        }
    }
    let mut ids = HashMap::<String, usize>::new();
    for s in &mut out.strands {
        let geo = canonical_json_string(&canonical_geo_strand(s)).map_err(|e| e.to_string())?;
        let key = format!(
            "{:?}_{}",
            s.role,
            sha256_prefixed_str(&geo).trim_start_matches("sha256:")[..16].to_string()
        );
        let n = ids.entry(key.clone()).or_default();
        s.strand_id = if *n == 0 {
            key.clone()
        } else {
            format!("{key}_{}", *n + 1)
        };
        *n += 1;
    }
    out.summary = NanostructureSummary {
        helix_count: out.helices.len(),
        strand_count: out.strands.len(),
        scaffold_count: out
            .strands
            .iter()
            .filter(|s| s.role == NanostructureStrandRole::Scaffold)
            .count(),
        staple_count: out
            .strands
            .iter()
            .filter(|s| s.role == NanostructureStrandRole::Staple)
            .count(),
        crossover_count: out.strands.iter().map(|s| s.crossover_count).sum(),
        insertion_count: out
            .strands
            .iter()
            .flat_map(|s| &s.domains_5prime_to_3prime)
            .map(|d| d.insertions.len())
            .sum(),
        deletion_count: out
            .strands
            .iter()
            .flat_map(|s| &s.domains_5prime_to_3prime)
            .map(|d| d.deletions_0based.len())
            .sum(),
        assigned_sequence_count: out
            .strands
            .iter()
            .filter(|s| s.sequence_state == NanostructureSequenceState::Assigned)
            .count(),
    };
    let semantic = Semantic {
        grid: &out.grid,
        helices: &out.helices,
        strands: &out.strands,
        losses: &out.losses,
        unsupported: &out.unsupported_features,
    };
    out.semantic_sha256 =
        sha256_prefixed_str(&canonical_json_string(&semantic).map_err(|e| e.to_string())?);
    let mut topology: Vec<_> = out.strands.iter().map(canonical_geo_strand).collect();
    topology.sort();
    out.topology_sha256 =
        sha256_prefixed_str(&canonical_json_string(&topology).map_err(|e| e.to_string())?);

    let mut positions = Vec::with_capacity(out.helices.len());
    let mut seen_positions = BTreeSet::new();
    let mut comparable_positions = true;
    for helix in &out.helices {
        match helix.grid_position {
            Some(position) if seen_positions.insert(position) => {
                positions.push((helix.helix_id, position));
            }
            _ => comparable_positions = false,
        }
    }
    if comparable_positions {
        positions.sort();
        out.geometry_sha256 = Some(sha256_prefixed_str(
            &canonical_json_string(&(positions, topology)).map_err(|e| e.to_string())?,
        ));
    } else {
        out.geometry_sha256 = None;
        out.warnings.push(NanostructureIssue {
            code: "geometry_digest_unavailable".into(),
            path: "helices[*].grid_position".into(),
            detail: "A geometry digest requires one distinct grid position for every helix; topology_sha256 remains available".into(),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> String {
        format!(
            "{}/test_files/fixtures/nanostructures/two_helix/{name}",
            env!("CARGO_MANIFEST_DIR")
        )
    }

    fn inspect_value(value: &Value) -> Result<NanostructureDesignReport, String> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("design.sc");
        std::fs::write(&path, serde_json::to_vec(value).unwrap()).unwrap();
        inspect(&NanostructureInspectionRequest {
            path: path.display().to_string(),
            format: NanostructureFormatHint::Auto,
        })
    }

    #[test]
    fn scadnano_and_cadnano_preserve_geometry_but_report_losses() {
        let sc = inspect(&NanostructureInspectionRequest {
            path: fixture("two-helix.sc"),
            format: NanostructureFormatHint::Auto,
        })
        .unwrap();
        let ca = inspect(&NanostructureInspectionRequest {
            path: fixture("two-helix.cadnano-v2.json"),
            format: NanostructureFormatHint::Auto,
        })
        .unwrap();
        assert_eq!(
            sc.source.raw_sha256,
            "sha256:92a0e989cc675cf20561ee1d15bdd84dd47880f7c476ae8c795949f18daa26d8"
        );
        assert_eq!(
            ca.source.raw_sha256,
            "sha256:a1d579db1fbf23e5b9a00f2f605e60fee3b43a643208ddd854ffdec93a5a79a1"
        );
        assert_eq!(sc.summary.helix_count, 2);
        assert_eq!(sc.summary.strand_count, 3);
        assert_eq!(sc.summary.assigned_sequence_count, 3);
        assert_eq!(ca.summary.assigned_sequence_count, 0);
        assert_eq!(sc.topology_sha256, ca.topology_sha256);
        assert_eq!(sc.geometry_sha256, ca.geometry_sha256);
        assert!(sc.geometry_sha256.is_some());
        assert_ne!(sc.semantic_sha256, ca.semantic_sha256);
        assert!(
            ca.losses
                .iter()
                .any(|x| x.code == "cadnano_v2_sequences_unavailable")
        );
    }

    #[test]
    fn topology_distinguishes_closure_and_geometry_binds_helix_positions() {
        let base_value: Value = serde_json::from_str(include_str!(
            "../test_files/fixtures/nanostructures/two_helix/two-helix.sc"
        ))
        .unwrap();
        let base = inspect_value(&base_value).unwrap();

        let mut closed_value = base_value.clone();
        closed_value["strands"][0]["circular"] = Value::Bool(true);
        let closed = inspect_value(&closed_value).unwrap();
        assert_ne!(base.topology_sha256, closed.topology_sha256);
        assert_ne!(base.geometry_sha256, closed.geometry_sha256);

        let mut moved_value = base_value.clone();
        moved_value["helices"][1]["grid_position"] = serde_json::json!([4, 7]);
        let moved = inspect_value(&moved_value).unwrap();
        assert_eq!(base.topology_sha256, moved.topology_sha256);
        assert_ne!(base.geometry_sha256, moved.geometry_sha256);

        let mut unpositioned_value = base_value.clone();
        unpositioned_value["helices"][1]
            .as_object_mut()
            .unwrap()
            .remove("grid_position");
        let unpositioned = inspect_value(&unpositioned_value).unwrap();
        assert_eq!(base.topology_sha256, unpositioned.topology_sha256);
        assert_eq!(unpositioned.geometry_sha256, None);
        assert!(
            unpositioned
                .warnings
                .iter()
                .any(|issue| issue.code == "geometry_digest_unavailable")
        );

        let mut rotated = closed.strands[0].clone();
        rotated.domains_5prime_to_3prime.rotate_left(1);
        assert_eq!(
            canonical_geo_strand(&closed.strands[0]),
            canonical_geo_strand(&rotated)
        );
    }

    #[test]
    fn geometry_length_overflow_is_an_input_error() {
        let value = serde_json::json!({
            "version": "0.21.1",
            "grid": "square",
            "helices": [{"idx": 0, "grid_position": [0, 0]}],
            "strands": [{
                "domains": [{
                    "helix": 0,
                    "forward": true,
                    "start": 0,
                    "end": i64::MAX,
                    "insertions": [[0, i64::MAX], [1, i64::MAX]]
                }]
            }]
        });
        let error = inspect_value(&value).unwrap_err();
        assert!(error.contains("overflow"), "{error}");
    }

    #[test]
    fn sequenced_loopouts_and_extensions_return_an_explicit_partial_report() {
        let value = serde_json::json!({
            "version": "0.21.1",
            "grid": "square",
            "helices": [
                {"idx": 0, "grid_position": [0, 0]},
                {"idx": 1, "grid_position": [0, 1]}
            ],
            "strands": [{
                "name": "partial-with-sequence",
                "sequence": "ACGTAAACGTTTT",
                "domains": [
                    {"helix": 0, "forward": true, "start": 0, "end": 4},
                    {"loopout": 2},
                    {"helix": 1, "forward": false, "start": 0, "end": 4},
                    {"extension_num_bases": 3}
                ]
            }]
        });
        let report = inspect_value(&value).unwrap();
        let strand = &report.strands[0];
        assert_eq!(
            report.completeness,
            NanostructureCompleteness::PartialUnsupported
        );
        assert_eq!(strand.sequence_state, NanostructureSequenceState::Assigned);
        assert_eq!(strand.sequence_length_nt, Some(13));
        assert_eq!(strand.geometry_length_nt, 8);
        assert_eq!(strand.domains_5prime_to_3prime.len(), 2);
        assert_eq!(strand.crossover_count, 0);
        let codes: BTreeSet<_> = report
            .unsupported_features
            .iter()
            .map(|issue| issue.code.as_str())
            .collect();
        assert!(codes.contains("unsupported_loopout_domain"));
        assert!(codes.contains("unsupported_extension_domain"));
    }
    #[test]
    fn oversized_regular_file_is_rejected_before_json_decode() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("oversized.sc");
        let file = std::fs::File::create(&path).unwrap();
        file.set_len(MAX_BYTES + 1).unwrap();
        let error = inspect(&NanostructureInspectionRequest {
            path: path.display().to_string(),
            format: NanostructureFormatHint::Auto,
        })
        .unwrap_err();
        assert!(error.contains("byte limit"), "{error}");
    }

    #[test]
    fn malformed_cadnano_link_is_rejected() {
        let mut d: Value = serde_json::from_str(include_str!(
            "../test_files/fixtures/nanostructures/two_helix/two-helix.cadnano-v2.json"
        ))
        .unwrap();
        d["vstrands"][0]["scaf"][0][2] = Value::from(99);
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("bad.json");
        std::fs::write(&p, serde_json::to_vec(&d).unwrap()).unwrap();
        let e = inspect(&NanostructureInspectionRequest {
            path: p.display().to_string(),
            format: NanostructureFormatHint::Auto,
        })
        .unwrap_err();
        assert!(e.contains("missing next node"));
    }
}
