//! Deterministic SVG projection of portable molecular operation/product DAGs.

use gentle_protocol::molecular_workflow::{MolecularGraphNodeKind, MolecularOperationProductGraph};
use std::collections::{BTreeMap, BTreeSet};

fn escape_xml(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

fn compact(value: &str, max_chars: usize) -> String {
    let value = value.trim();
    if value.chars().count() <= max_chars {
        return value.to_string();
    }
    let mut out = value
        .chars()
        .take(max_chars.saturating_sub(1))
        .collect::<String>();
    out.push('…');
    out
}

fn layout_layers(graph: &MolecularOperationProductGraph) -> BTreeMap<String, usize> {
    let mut outgoing: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    let mut indegree: BTreeMap<&str, usize> = graph
        .nodes
        .iter()
        .map(|node| (node.id.as_str(), 0usize))
        .collect();
    for edge in &graph.edges {
        outgoing
            .entry(edge.from.as_str())
            .or_default()
            .push(edge.to.as_str());
        *indegree
            .get_mut(edge.to.as_str())
            .expect("validated target") += 1;
    }
    for targets in outgoing.values_mut() {
        targets.sort_unstable();
    }
    let mut ready: BTreeSet<&str> = indegree
        .iter()
        .filter_map(|(id, count)| (*count == 0).then_some(*id))
        .collect();
    let mut layers: BTreeMap<String, usize> = indegree
        .keys()
        .map(|id| ((*id).to_string(), 0usize))
        .collect();
    while let Some(id) = ready.pop_first() {
        let next_layer = layers[id] + 1;
        for target in outgoing.get(id).into_iter().flatten() {
            let entry = layers.get_mut(*target).expect("validated target");
            *entry = (*entry).max(next_layer);
            let count = indegree.get_mut(target).expect("validated target");
            *count -= 1;
            if *count == 0 {
                ready.insert(target);
            }
        }
    }
    layers
}

/// Render one validated operation/product graph as deterministic, accessible SVG.
pub fn render_molecular_operation_product_graph_svg(
    graph: &MolecularOperationProductGraph,
) -> String {
    render_molecular_operation_product_graph_svg_with_selection(graph, &BTreeSet::new())
}

/// Render the same portable graph with a UI-only selection outline.
/// Selection changes neither the graph nor its stable node identities.
pub fn render_molecular_operation_product_graph_svg_with_selection(
    graph: &MolecularOperationProductGraph,
    selected_node_ids: &BTreeSet<String>,
) -> String {
    render_workflow_with_regions(graph, selected_node_ids).0
}

/// Workflow node IDs and rectangles in SVG viewBox coordinates (x, y, width, height).
pub type WorkflowRegions = BTreeMap<String, [f32; 4]>;

/// Generate the interactive surface and the exported drawing from one layout.
pub fn render_workflow_with_regions(
    graph: &MolecularOperationProductGraph,
    selected_node_ids: &BTreeSet<String>,
) -> (String, WorkflowRegions) {
    let mut regions = WorkflowRegions::new();
    if let Err(message) = graph.validate() {
        return (
            format!(
                "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"900\" height=\"180\" role=\"img\"><title>Invalid molecular graph</title><rect width=\"900\" height=\"180\" fill=\"#fff5f5\"/><text x=\"30\" y=\"70\" font-family=\"sans-serif\" font-size=\"24\" fill=\"#991b1b\">Invalid molecular graph</text><text x=\"30\" y=\"110\" font-family=\"sans-serif\" font-size=\"15\" fill=\"#7f1d1d\">{}</text></svg>",
                escape_xml(&compact(&message, 100))
            ),
            regions,
        );
    }

    let layers = layout_layers(graph);
    let max_layer = layers.values().copied().max().unwrap_or(0);
    let mut by_layer: Vec<Vec<&str>> = vec![vec![]; max_layer + 1];
    for node in &graph.nodes {
        by_layer[layers[&node.id]].push(node.id.as_str());
    }
    for ids in &mut by_layer {
        ids.sort_unstable();
    }

    let node_w = 300.0_f32;
    let node_h = 188.0_f32;
    let caption_w = graph
        .edges
        .iter()
        .map(|edge| edge.label.chars().count().min(32))
        .max()
        .unwrap_or(0) as f32
        * 7.0
        + 24.0;
    let layer_gap = caption_w + 56.0;
    let row_gap = 34.0_f32;
    let margin_x = 48.0_f32;
    let margin_y = 126.0_f32;
    let max_rows = by_layer.iter().map(Vec::len).max().unwrap_or(1).max(1);
    let body_h = max_rows as f32 * node_h + (max_rows.saturating_sub(1)) as f32 * row_gap;
    let nonclaim_count = graph.non_claims.len().max(1);
    let footer_h = 58.0_f32 + nonclaim_count as f32 * 22.0;
    let width = margin_x * 2.0 + (max_layer + 1) as f32 * node_w + max_layer as f32 * layer_gap;
    let height = margin_y + body_h + footer_h;

    let mut positions: BTreeMap<&str, (f32, f32)> = BTreeMap::new();
    let mut parents: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for edge in &graph.edges {
        parents.entry(&edge.to).or_default().push(&edge.from);
    }
    let pitch = node_h + row_gap;
    for (layer, ids) in by_layer.iter().enumerate() {
        let column_h = ids.len() as f32 * node_h + ids.len().saturating_sub(1) as f32 * row_gap;
        let start_y = margin_y + (body_h - column_h) / 2.0;
        // Follow the parent lanes, not alphabetical order in each column.
        // This keeps the parallel backbone branch clear of the longer insert branch.
        let mut lanes: Vec<_> = ids
            .iter()
            .enumerate()
            .map(|(row, &id)| {
                let y = match parents.get(id) {
                    Some(inputs) => {
                        inputs.iter().map(|&p| positions[p].1).sum::<f32>() / inputs.len() as f32
                    }
                    None => start_y + row as f32 * pitch,
                };
                (id, y)
            })
            .collect();
        lanes.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut next_y = margin_y;
        for (row, (id, desired)) in lanes.into_iter().enumerate() {
            let last_y = margin_y + (max_rows - ids.len() + row) as f32 * pitch;
            let y = desired.max(next_y).min(last_y);
            positions.insert(id, (margin_x + layer as f32 * (node_w + layer_gap), y));
            next_y = y + pitch;
        }
    }

    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\" role=\"img\" aria-labelledby=\"mw-title mw-desc\" data-graph-id=\"{}\">",
        escape_xml(&graph.graph_id)
    );
    svg.push_str(&format!(
        "<title id=\"mw-title\">{}</title><desc id=\"mw-desc\">{}</desc>",
        escape_xml(&graph.title),
        escape_xml(&graph.summary)
    ));
    svg.push_str("<defs><marker id=\"mw-arrow\" markerWidth=\"10\" markerHeight=\"10\" refX=\"9\" refY=\"5\" orient=\"auto\"><path d=\"M0,0 L10,5 L0,10 Z\" fill=\"#526b77\"/></marker><style>.mw-title{font:700 29px sans-serif;fill:#123746}.mw-summary{font:500 15px sans-serif;fill:#405b66}.mw-label{font:700 16px sans-serif;fill:#102f3a}.mw-kind{font:600 12px sans-serif;fill:#31525e}.mw-status{font:600 11px sans-serif;fill:#ffffff}.mw-detail{font:500 11px sans-serif;fill:#405b66}.mw-edge{stroke:#526b77;stroke-width:2.5;fill:none;marker-end:url(#mw-arrow)}.mw-edge-label{font:600 10px sans-serif;fill:#405b66}.mw-nonclaim{font:600 12px sans-serif;fill:#8a4b08}</style></defs>");
    svg.push_str(&format!(
        "<rect width=\"{width:.0}\" height=\"{height:.0}\" fill=\"#f5fafb\"/><text class=\"mw-title\" x=\"48\" y=\"45\">{}</text><text class=\"mw-summary\" x=\"48\" y=\"74\">{}</text>",
        escape_xml(&compact(&graph.title, 90)),
        escape_xml(&compact(&graph.summary, 145))
    ));

    let mut captions_per_source = BTreeMap::<&str, usize>::new();
    for edge in &graph.edges {
        let (x1, y1) = positions[edge.from.as_str()];
        let (x2, y2) = positions[edge.to.as_str()];
        let start_x = x1 + node_w;
        let start_y = y1 + node_h / 2.0;
        let end_x = x2;
        let end_y = y2 + node_h / 2.0;
        // Keep the caption on a straight segment, before the final bend.
        let bend_x = end_x - 56.0;
        let mid_x = (bend_x + end_x) / 2.0;
        svg.push_str(&format!(
            "<path class=\"mw-edge\" data-from=\"{}\" data-to=\"{}\" d=\"M {start_x:.1} {start_y:.1} H {bend_x:.1} C {mid_x:.1} {start_y:.1}, {mid_x:.1} {end_y:.1}, {end_x:.1} {end_y:.1}\"/>",
            escape_xml(&edge.from),
            escape_xml(&edge.to)
        ));
        if !edge.label.trim().is_empty() {
            let slot = captions_per_source.entry(&edge.from).or_default();
            svg.push_str(&format!(
                "<text class=\"mw-edge-label\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>",
                start_x + caption_w / 2.0,
                start_y - 9.0 - *slot as f32 * 16.0,
                escape_xml(&compact(&edge.label, 32))
            ));
            *slot += 1;
        }
    }

    for node in &graph.nodes {
        let (x, y) = positions[node.id.as_str()];
        regions.insert(node.id.clone(), [x, y, node_w, node_h]);
        let (fill, stroke, badge) = match node.kind {
            MolecularGraphNodeKind::Operation => ("#e8f1ff", "#376f9f", "#376f9f"),
            MolecularGraphNodeKind::Product => ("#eaf8ef", "#3d7c58", "#3d7c58"),
        };
        let kind = match node.kind {
            MolecularGraphNodeKind::Operation => "OPERATION",
            MolecularGraphNodeKind::Product => "PRODUCT / STATE",
        };
        let detail_lines = if let Some(product) = node.product.as_ref() {
            let mut lines = vec![product.binding_status.label().to_string()];
            let geometry = match (&product.topology, product.length_bp) {
                (Some(topology), Some(length_bp)) => format!("{topology} · {length_bp} bp"),
                (Some(topology), None) => topology.clone(),
                (None, Some(length_bp)) => format!("{length_bp} bp"),
                (None, None) => String::new(),
            };
            if !geometry.is_empty() {
                lines.push(geometry);
            }
            if let Some(left) = &product.left_end {
                lines.push(format!("left: {left}"));
            }
            if let Some(right) = &product.right_end {
                lines.push(format!("right: {right}"));
            }
            if let Some(coordinates) = product.coordinate_summary.as_deref() {
                lines.push(coordinates.to_string());
            }
            lines
        } else {
            vec![node.description.clone()]
        };
        let selected = selected_node_ids.contains(&node.id);
        let selection = if selected {
            format!("<rect data-selection-outline=\"true\" x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"18\" fill=\"none\" stroke=\"#ff8c00\" stroke-width=\"5\"/>", x - 5.0, y - 5.0, node_w + 10.0, node_h + 10.0)
        } else { String::new() };
        svg.push_str(&format!(
            "<g data-node-id=\"{}\" data-node-kind=\"{}\" data-claim-status=\"{}\" data-selected=\"{}\">{}<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{node_w:.1}\" height=\"{node_h:.1}\" rx=\"14\" fill=\"{fill}\" stroke=\"{stroke}\" stroke-width=\"2\"/><text class=\"mw-kind\" x=\"{:.1}\" y=\"{:.1}\">{kind}</text><text class=\"mw-label\" x=\"{:.1}\" y=\"{:.1}\">{}</text><rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"20\" rx=\"10\" fill=\"{badge}\"/><text class=\"mw-status\" x=\"{:.1}\" y=\"{:.1}\">{}</text>",
            escape_xml(&node.id),
            match node.kind { MolecularGraphNodeKind::Operation => "operation", MolecularGraphNodeKind::Product => "product" },
            escape_xml(node.claim_status.label()),
            selected,
            selection,
            x + 14.0,
            y + 22.0,
            x + 14.0,
            y + 48.0,
            escape_xml(&compact(&node.label, 31)),
            x + 14.0,
            y + 62.0,
            (node.claim_status.label().chars().count() as f32 * 6.4 + 22.0).min(node_w - 28.0),
            x + 24.0,
            y + 76.0,
            escape_xml(node.claim_status.label())
        ));
        for (index, detail) in detail_lines.iter().enumerate() {
            svg.push_str(&format!(
                "<text class=\"mw-detail\" x=\"{:.1}\" y=\"{:.1}\">{}</text>",
                x + 14.0,
                y + 103.0 + index as f32 * 17.0,
                escape_xml(&compact(detail, 39))
            ));
        }
        svg.push_str("</g>");
    }

    let nonclaims = if graph.non_claims.is_empty() {
        vec!["No experimental completion is implied by this graph.".to_string()]
    } else {
        graph.non_claims.clone()
    };
    for (index, nonclaim) in nonclaims.iter().enumerate() {
        svg.push_str(&format!(
            "<text class=\"mw-nonclaim\" data-nonclaim-index=\"{}\" x=\"48\" y=\"{:.1}\">Boundary {}: {}</text>",
            index,
            margin_y + body_h + 38.0 + index as f32 * 22.0,
            index + 1,
            escape_xml(&compact(nonclaim, 155))
        ));
    }
    svg.push_str("</svg>");
    (svg, regions)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle_protocol::molecular_workflow::{
        MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA, MolecularGraphClaimStatus,
        MolecularOperationProductEdge, MolecularOperationProductNode, MolecularProductDescriptor,
    };

    #[test]
    fn svg_retains_parallel_join_identity_and_claim_status() {
        let product = |id: &str| MolecularOperationProductNode {
            id: id.into(),
            label: id.into(),
            claim_status: MolecularGraphClaimStatus::IdealisedComputedState,
            product: Some(MolecularProductDescriptor::default()),
            ..Default::default()
        };
        let operation = |id: &str| MolecularOperationProductNode {
            id: id.into(),
            kind: MolecularGraphNodeKind::Operation,
            label: id.into(),
            claim_status: MolecularGraphClaimStatus::PlannedOperation,
            ..Default::default()
        };
        let graph = MolecularOperationProductGraph {
            schema: MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA.into(),
            graph_id: "clone_graph".into(),
            title: "Clone graph".into(),
            summary: "Parallel digests converge at ligation".into(),
            nodes: vec![
                product("insert"),
                product("vector"),
                operation("digest_insert"),
                operation("digest_vector"),
                product("insert_fragment"),
                product("vector_fragment"),
                operation("ligate"),
                product("clone"),
            ],
            edges: [
                ("insert", "digest_insert"),
                ("digest_insert", "insert_fragment"),
                ("vector", "digest_vector"),
                ("digest_vector", "vector_fragment"),
                ("insert_fragment", "ligate"),
                ("vector_fragment", "ligate"),
                ("ligate", "clone"),
            ]
            .into_iter()
            .map(|(from, to)| MolecularOperationProductEdge {
                from: from.into(),
                to: to.into(),
                label: String::new(),
            })
            .collect(),
            non_claims: vec![
                "No physical assembly is observed.".into(),
                "A sequence preview is not evidence that PCR occurred.".into(),
            ],
            ..Default::default()
        };
        let svg = render_molecular_operation_product_graph_svg(&graph);
        assert!(svg.contains("data-graph-id=\"clone_graph\""));
        assert!(svg.contains("data-node-id=\"digest_insert\""));
        assert!(svg.contains("data-node-id=\"digest_vector\""));
        assert!(svg.contains("data-node-id=\"ligate\""));
        assert!(svg.contains("data-from=\"insert_fragment\" data-to=\"ligate\""));
        assert!(svg.contains("data-from=\"vector_fragment\" data-to=\"ligate\""));
        assert!(svg.contains("planned operation"));
        assert!(svg.contains("No physical assembly is observed."));
        assert!(svg.contains("A sequence preview is not evidence that PCR occurred."));
        assert!(svg.contains("data-nonclaim-index=\"1\""));
        assert!(!svg.contains("NaN"));
        assert!(svg::read(&svg).is_ok(), "renderer must emit valid SVG XML");

        let selected = BTreeSet::from(["ligate".to_string()]);
        let selected_svg = render_molecular_operation_product_graph_svg_with_selection(
            &graph,
            &selected,
        );
        assert!(selected_svg.contains("data-node-id=\"ligate\""));
        assert!(selected_svg.contains("data-selected=\"true\""));
        assert!(selected_svg.contains("data-selection-outline=\"true\""));
        assert_eq!(selected_svg.matches("data-selection-outline").count(), 1);
        assert!(svg::read(&selected_svg).is_ok());
    }
}
