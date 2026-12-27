//! Lineage graph and container/arrangement helper routines.
//!
//! Container-first project semantics and lineage bookkeeping live together here
//! because most mutations need to keep both models in sync.
//!
//! Look here for:
//! - lineage-node creation and lookup helpers
//! - container/arrangement/rack bookkeeping tied to sequence mutations
//! - macro-instance/container-state synchronization utilities

use super::*;
use std::fs;

#[path = "lineage_containers/equipment.rs"]
mod equipment;

const SAFE_LOCK_RACK_BODY_SCAD: &str = r#"        linear_extrude(height=rack_height)
            hull() {
                for (x = [corner_radius, outer_width - corner_radius])
                    for (y = [corner_radius, outer_depth - corner_radius])
                        translate([x, y]) circle(r=corner_radius);
            }
"#;

const STORAGE_BOX_SCAD: &str = r#"
// part=all places the lid beside the box; box/insert/lid isolate parts for inspection.
part = "all";
cell_count = rows * columns;
module gentle_storage_box() {
    difference() {
        cube([exterior_width_mm, exterior_depth_mm, exterior_height_mm]);
        translate([wall_thickness_mm, wall_thickness_mm, wall_thickness_mm])
            cube([interior_width_mm, interior_depth_mm, interior_height_mm + 0.1]);
    }
}
module gentle_storage_box_insert() {
    translate([wall_thickness_mm, wall_thickness_mm, wall_thickness_mm])
    difference() {
        cube([interior_width_mm, interior_depth_mm, divider_height_mm]);
        // Blocked coordinates are still physical square cells.
        for (row = [0 : rows - 1])
            for (column = [0 : columns - 1])
                translate([column * pitch_mm, row * pitch_mm, -0.05])
                    cube([cell_width_mm, cell_width_mm, divider_height_mm + 0.1]);
    }
}
module gentle_storage_box_lid() {
    difference() {
        cube([lid_exterior_width_mm, lid_exterior_depth_mm, lid_exterior_height_mm]);
        translate([wall_thickness_mm, wall_thickness_mm, -0.05])
            cube([lid_inner_width_mm, lid_inner_depth_mm, lid_skirt_height_mm + 0.05]);
    }
}
if (part == "all" || part == "box") gentle_storage_box();
if (part == "all" || part == "insert") gentle_storage_box_insert();
// Ten millimetres is display separation, not a fit dimension.
if (part == "all") translate([exterior_width_mm + 10, 0, 0]) gentle_storage_box_lid();
if (part == "lid") gentle_storage_box_lid();
"#;

impl GentleEngine {
    pub(super) fn normalize_serial_gel_ladders_from_iter<I>(iter: I) -> Vec<String>
    where
        I: IntoIterator<Item = String>,
    {
        let mut ladders = Vec::new();
        let mut seen = HashSet::new();
        for value in iter {
            let trimmed = value.trim();
            if trimmed.is_empty() {
                continue;
            }
            let normalized = trimmed.to_string();
            if seen.insert(normalized.clone()) {
                ladders.push(normalized);
            }
        }
        ladders
    }

    pub(super) fn normalize_serial_gel_ladders_owned(ladders: Option<Vec<String>>) -> Vec<String> {
        Self::normalize_serial_gel_ladders_from_iter(ladders.unwrap_or_default())
    }

    pub(super) fn normalize_serial_gel_ladders_slice(ladders: &[String]) -> Vec<String> {
        Self::normalize_serial_gel_ladders_from_iter(ladders.iter().cloned())
    }

    pub(super) fn add_lineage_node(
        &mut self,
        seq_id: &str,
        origin: SequenceOrigin,
        created_by_op: Option<&str>,
    ) -> NodeId {
        self.state.lineage.next_node_counter += 1;
        let node_id = format!("n-{}", self.state.lineage.next_node_counter);
        let node = LineageNode {
            node_id: node_id.clone(),
            seq_id: seq_id.to_string(),
            created_by_op: created_by_op.map(|s| s.to_string()),
            origin,
            created_at_unix_ms: Self::now_unix_ms(),
        };
        self.state
            .lineage
            .seq_to_node
            .insert(seq_id.to_string(), node_id.clone());
        self.state.lineage.nodes.insert(node_id.clone(), node);
        node_id
    }

    pub(super) fn ensure_lineage_node(&mut self, seq_id: &str) -> NodeId {
        if let Some(node_id) = self.state.lineage.seq_to_node.get(seq_id) {
            return node_id.clone();
        }
        self.add_lineage_node(seq_id, SequenceOrigin::ImportedUnknown, None)
    }

    pub(super) fn bind_existing_lineage_nodes_to_operation(
        &mut self,
        seq_ids: &[SeqId],
        op_id: &str,
    ) -> Result<(), EngineError> {
        for seq_id in seq_ids {
            let node_id = self
                .state
                .lineage
                .seq_to_node
                .get(seq_id)
                .cloned()
                .ok_or_else(|| {
                    EngineError::internal(format!(
                        "Cannot bind sequence '{seq_id}' to operation '{op_id}': lineage node is missing"
                    ))
                })?;
            let node = self.state.lineage.nodes.get_mut(&node_id).ok_or_else(|| {
                EngineError::internal(format!(
                    "Cannot bind sequence '{seq_id}' to operation '{op_id}': lineage node '{node_id}' is missing"
                ))
            })?;
            node.created_by_op = Some(op_id.to_string());
        }
        Ok(())
    }

    pub(super) fn next_macro_instance_id(&mut self) -> String {
        loop {
            self.state.lineage.next_macro_instance_counter += 1;
            let candidate = format!("macro-{}", self.state.lineage.next_macro_instance_counter);
            if !self
                .state
                .lineage
                .macro_instances
                .iter()
                .any(|instance| instance.macro_instance_id == candidate)
            {
                return candidate;
            }
        }
    }

    /// Append one macro-instance audit record, allocating ids/defaults as
    /// needed.
    pub fn record_lineage_macro_instance(&mut self, mut instance: LineageMacroInstance) -> String {
        if instance.macro_instance_id.trim().is_empty() {
            instance.macro_instance_id = self.next_macro_instance_id();
        } else if self
            .state
            .lineage
            .macro_instances
            .iter()
            .any(|existing| existing.macro_instance_id == instance.macro_instance_id)
        {
            instance.macro_instance_id = self.next_macro_instance_id();
        }
        if instance.created_at_unix_ms == 0 {
            instance.created_at_unix_ms = Self::now_unix_ms();
        }
        instance.run_id = instance.run_id.trim().to_string();
        if instance.run_id.is_empty() {
            instance.run_id = "macro".to_string();
        }
        self.state.lineage.macro_instances.push(instance.clone());
        instance.macro_instance_id
    }

    /// Borrow the persistent macro-instance audit trail in insertion order.
    pub fn lineage_macro_instances(&self) -> &[LineageMacroInstance] {
        &self.state.lineage.macro_instances
    }

    pub(super) fn reconcile_lineage_nodes(&mut self) {
        let seq_ids: Vec<String> = self.state.sequences.keys().cloned().collect();
        for seq_id in seq_ids {
            let _ = self.ensure_lineage_node(&seq_id);
        }
    }

    pub(super) fn next_container_id(&mut self) -> ContainerId {
        loop {
            self.state.container_state.next_container_counter += 1;
            let id = format!(
                "container-{}",
                self.state.container_state.next_container_counter
            );
            if !self.state.container_state.containers.contains_key(&id) {
                return id;
            }
        }
    }

    pub(super) fn next_arrangement_id(&mut self) -> String {
        loop {
            self.state.container_state.next_arrangement_counter += 1;
            let id = format!(
                "arrangement-{}",
                self.state.container_state.next_arrangement_counter
            );
            if !self.state.container_state.arrangements.contains_key(&id) {
                return id;
            }
        }
    }

    pub(super) fn next_rack_id(&mut self) -> String {
        loop {
            self.state.container_state.next_rack_counter += 1;
            let id = format!("rack-{}", self.state.container_state.next_rack_counter);
            if !self.state.container_state.racks.contains_key(&id) {
                return id;
            }
        }
    }

    fn normalize_arrangement_lane_role_labels(
        lane_container_ids: &[ContainerId],
        lane_role_labels: Option<Vec<String>>,
    ) -> Vec<String> {
        let mut out = lane_container_ids
            .iter()
            .enumerate()
            .map(|(idx, _)| format!("lane_{}", idx + 1))
            .collect::<Vec<_>>();
        if let Some(input) = lane_role_labels {
            for (idx, value) in input.into_iter().enumerate().take(out.len()) {
                let trimmed = value.trim();
                if !trimmed.is_empty() {
                    out[idx] = trimmed.to_string();
                }
            }
        }
        out
    }

    fn arrangement_ladder_pair(arrangement: &Arrangement) -> Option<(String, String)> {
        match arrangement.ladders.as_slice() {
            [] => None,
            [name] => Some((name.clone(), name.clone())),
            [left, right, ..] => Some((left.clone(), right.clone())),
        }
    }

    fn choose_smallest_rack_profile_for_slots(
        slot_count: usize,
        prefer_plate: bool,
    ) -> Result<RackProfileKind, EngineError> {
        let profile_order: &[RackProfileKind] = if prefer_plate {
            &[
                RackProfileKind::Plate6,
                RackProfileKind::Plate12,
                RackProfileKind::Plate24,
                RackProfileKind::Plate48,
                RackProfileKind::Plate96,
                RackProfileKind::Plate384,
            ]
        } else {
            &[
                RackProfileKind::SmallTube4x6,
                RackProfileKind::Plate6,
                RackProfileKind::Plate12,
                RackProfileKind::Plate24,
                RackProfileKind::Plate48,
                RackProfileKind::Plate96,
                RackProfileKind::Plate384,
            ]
        };
        for kind in profile_order {
            if slot_count <= kind.capacity() {
                return Ok(*kind);
            }
        }
        Err(EngineError {
            code: ErrorCode::InvalidInput,
            message: format!(
                "No built-in rack profile can fit {slot_count} occupied positions (max supported: {})",
                RackProfileKind::Plate384.capacity()
            ),

            cause_chain: vec![],
        })
    }

    fn validate_custom_rack_profile_dimensions(
        rows: usize,
        columns: usize,
    ) -> Result<(), EngineError> {
        gentle_protocol::labware::admit_rack_grid(rows, columns)
            .map(|_| ())
            .map_err(|message| EngineError {
                code: ErrorCode::InvalidInput,
                message,
                cause_chain: vec![],
            })
    }

    pub(crate) fn rack_coordinate_from_index(
        profile: &RackProfileSnapshot,
        index: usize,
    ) -> Result<String, EngineError> {
        let available = Self::rack_available_coordinates_in_fill_order(profile)?;
        if index >= available.len() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack slot index {index} is outside available rack capacity {}",
                    available.len()
                ),

                cause_chain: vec![],
            });
        }
        Ok(available[index].clone())
    }

    pub(crate) fn rack_row_label_from_index(mut row: usize) -> String {
        let mut out = String::new();
        row += 1;
        while row > 0 {
            let rem = ((row - 1) % 26) as u8;
            out.push((b'A' + rem) as char);
            row = (row - 1) / 26;
        }
        out.chars().rev().collect()
    }

    fn rack_row_index_from_label(label: &str) -> Result<usize, EngineError> {
        let trimmed = label.trim().to_ascii_uppercase();
        if trimmed.is_empty() || !trimmed.chars().all(|ch| ch.is_ascii_uppercase()) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Invalid rack row label '{label}'"),

                cause_chain: vec![],
            });
        }
        let mut value = 0usize;
        for ch in trimmed.chars() {
            value = value
                .checked_mul(26)
                .and_then(|acc| acc.checked_add((ch as u8 - b'A' + 1) as usize))
                .ok_or_else(|| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Rack row label '{}' is too large", label),

                    cause_chain: vec![],
                })?;
        }
        Ok(value.saturating_sub(1))
    }

    fn rack_parse_row_column_label(coordinate: &str) -> Result<(usize, usize), EngineError> {
        let trimmed = coordinate.trim().to_ascii_uppercase();
        if trimmed.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Rack coordinate cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let mut letters = String::new();
        let mut digits = String::new();
        for ch in trimmed.chars() {
            if ch.is_ascii_alphabetic() && digits.is_empty() {
                letters.push(ch);
            } else if ch.is_ascii_digit() {
                digits.push(ch);
            } else {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Invalid rack coordinate '{coordinate}'"),

                    cause_chain: vec![],
                });
            }
        }
        if letters.is_empty() || digits.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Invalid rack coordinate '{coordinate}'"),

                cause_chain: vec![],
            });
        }
        let row = Self::rack_row_index_from_label(&letters)?;
        let column = digits.parse::<usize>().map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!("Invalid rack coordinate '{coordinate}': {e}"),

            cause_chain: vec![],
        })?;
        if column == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Invalid rack coordinate '{coordinate}'"),

                cause_chain: vec![],
            });
        }
        Ok((row, column - 1))
    }

    pub(crate) fn rack_coordinate_from_row_column(
        profile: &RackProfileSnapshot,
        row: usize,
        column: usize,
    ) -> Result<String, EngineError> {
        Self::validate_custom_rack_profile_dimensions(profile.rows, profile.columns)?;
        if row >= profile.rows || column >= profile.columns {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack position ({}, {}) is outside profile {}x{}",
                    row, column, profile.rows, profile.columns
                ),

                cause_chain: vec![],
            });
        }
        Ok(format!(
            "{}{}",
            Self::rack_row_label_from_index(row),
            column + 1
        ))
    }

    fn rack_fill_ordinal(profile: &RackProfileSnapshot, row: usize, column: usize) -> usize {
        match profile.fill_direction {
            RackFillDirection::RowMajor => row * profile.columns + column,
            RackFillDirection::ColumnMajor => column * profile.rows + row,
        }
    }

    fn normalized_blocked_coordinates_for_profile(
        profile: &RackProfileSnapshot,
        blocked_coordinates: &[String],
        drop_out_of_bounds: bool,
    ) -> Result<Vec<String>, EngineError> {
        Self::validate_custom_rack_profile_dimensions(profile.rows, profile.columns)?;
        let mut rows = Vec::new();
        let mut seen = HashSet::new();
        for raw in blocked_coordinates {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                continue;
            }
            let (row, column) = Self::rack_parse_row_column_label(trimmed)?;
            if row >= profile.rows || column >= profile.columns {
                if drop_out_of_bounds {
                    continue;
                }
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Blocked rack coordinate '{}' is outside profile {}x{}",
                        trimmed, profile.rows, profile.columns
                    ),

                    cause_chain: vec![],
                });
            }
            let canonical = Self::rack_coordinate_from_row_column(profile, row, column)?;
            if seen.insert(canonical.clone()) {
                rows.push((Self::rack_fill_ordinal(profile, row, column), canonical));
            }
        }
        rows.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        Ok(rows.into_iter().map(|(_, coordinate)| coordinate).collect())
    }

    pub(crate) fn rack_available_coordinates_in_fill_order(
        profile: &RackProfileSnapshot,
    ) -> Result<Vec<String>, EngineError> {
        let blocked = Self::normalized_blocked_coordinates_for_profile(
            profile,
            &profile.blocked_coordinates,
            false,
        )?
        .into_iter()
        .collect::<HashSet<_>>();
        let mut out = Vec::with_capacity(profile.capacity().saturating_sub(blocked.len()));
        match profile.fill_direction {
            RackFillDirection::RowMajor => {
                for row in 0..profile.rows {
                    for column in 0..profile.columns {
                        let coordinate =
                            Self::rack_coordinate_from_row_column(profile, row, column)?;
                        if !blocked.contains(&coordinate) {
                            out.push(coordinate);
                        }
                    }
                }
            }
            RackFillDirection::ColumnMajor => {
                for column in 0..profile.columns {
                    for row in 0..profile.rows {
                        let coordinate =
                            Self::rack_coordinate_from_row_column(profile, row, column)?;
                        if !blocked.contains(&coordinate) {
                            out.push(coordinate);
                        }
                    }
                }
            }
        }
        Ok(out)
    }

    pub(crate) fn rack_index_from_coordinate(
        profile: &RackProfileSnapshot,
        coordinate: &str,
    ) -> Result<usize, EngineError> {
        let (row, column) = Self::rack_parse_row_column_label(coordinate)?;
        if row >= profile.rows || column >= profile.columns {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack coordinate '{}' is outside profile {}x{}",
                    coordinate, profile.rows, profile.columns
                ),

                cause_chain: vec![],
            });
        }
        let coordinate = Self::rack_coordinate_from_row_column(profile, row, column)?;
        let available = Self::rack_available_coordinates_in_fill_order(profile)?;
        available
            .iter()
            .position(|candidate| *candidate == coordinate)
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack coordinate '{}' is blocked or unavailable in profile {}x{}",
                    coordinate, profile.rows, profile.columns
                ),

                cause_chain: vec![],
            })
    }

    fn sorted_rack_placements(
        &self,
        rack: &Rack,
    ) -> Result<Vec<(usize, RackPlacementEntry)>, EngineError> {
        Self::validate_custom_rack_profile_dimensions(rack.profile.rows, rack.profile.columns)?;
        let mut rows = Vec::with_capacity(rack.placements.len());
        for entry in &rack.placements {
            let index = Self::rack_index_from_coordinate(&rack.profile, &entry.coordinate)?;
            rows.push((index, entry.clone()));
        }
        rows.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.order_index.cmp(&b.1.order_index)));
        Ok(rows)
    }

    fn reflow_rack_placements(
        profile: &RackProfileSnapshot,
        entries: &mut [RackPlacementEntry],
    ) -> Result<(), EngineError> {
        let available = Self::rack_available_coordinates_in_fill_order(profile)?;
        if entries.len() > available.len() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Profile {}x{} with current blocked coordinates can fit only {} occupied positions",
                    profile.rows,
                    profile.columns,
                    available.len()
                ),

                cause_chain: vec![],
            });
        }
        for (idx, entry) in entries.iter_mut().enumerate() {
            entry.coordinate = available[idx].clone();
        }
        Ok(())
    }

    fn reproject_rack_with_profile(
        &mut self,
        rack_id: &str,
        new_profile: RackProfileSnapshot,
    ) -> Result<(), EngineError> {
        let existing_rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let mut placements = self
            .sorted_rack_placements(&existing_rack)?
            .into_iter()
            .map(|(_, entry)| entry)
            .collect::<Vec<_>>();
        let available_capacity =
            Self::rack_available_coordinates_in_fill_order(&new_profile)?.len();
        if placements.len() > available_capacity {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack '{}' cannot switch to the requested profile because {} positions are occupied but only {} remain available",
                    rack_id,
                    placements.len(),
                    available_capacity
                ),

                cause_chain: vec![],
            });
        }
        Self::reflow_rack_placements(&new_profile, &mut placements)?;
        let rack = self
            .state
            .container_state
            .racks
            .get_mut(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        rack.profile = new_profile;
        rack.placements = placements;
        Ok(())
    }

    fn arrangement_rack_payload(
        &self,
        arrangement_id: &str,
    ) -> Result<Vec<(RackOccupant, String)>, EngineError> {
        let arrangement = self
            .state
            .container_state
            .arrangements
            .get(arrangement_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Arrangement '{arrangement_id}' not found"),

                cause_chain: vec![],
            })?;
        let mut payload = vec![];
        if let Some((left, right)) = Self::arrangement_ladder_pair(arrangement) {
            payload.push((
                RackOccupant::LadderReference { ladder_name: left },
                "ladder_left".to_string(),
            ));
            for (idx, container_id) in arrangement.lane_container_ids.iter().enumerate() {
                payload.push((
                    RackOccupant::Container {
                        container_id: container_id.clone(),
                    },
                    arrangement
                        .lane_role_labels
                        .get(idx)
                        .cloned()
                        .unwrap_or_else(|| format!("lane_{}", idx + 1)),
                ));
            }
            payload.push((
                RackOccupant::LadderReference { ladder_name: right },
                "ladder_right".to_string(),
            ));
        } else {
            for (idx, container_id) in arrangement.lane_container_ids.iter().enumerate() {
                payload.push((
                    RackOccupant::Container {
                        container_id: container_id.clone(),
                    },
                    arrangement
                        .lane_role_labels
                        .get(idx)
                        .cloned()
                        .unwrap_or_else(|| format!("lane_{}", idx + 1)),
                ));
            }
        }
        Ok(payload)
    }

    pub(super) fn add_serial_arrangement(
        &mut self,
        container_ids: &[ContainerId],
        arrangement_id: Option<String>,
        name: Option<String>,
        ladders: Option<Vec<String>>,
        lane_role_labels: Option<Vec<String>>,
        created_by_op: Option<&str>,
    ) -> Result<String, EngineError> {
        if container_ids.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "CreateArrangementSerial requires at least one container id".to_string(),

                cause_chain: vec![],
            });
        }
        let mut lane_container_ids: Vec<ContainerId> = vec![];
        let mut seen: HashSet<String> = HashSet::new();
        for container_id in container_ids {
            let trimmed = container_id.trim();
            if trimmed.is_empty() {
                continue;
            }
            if !self.state.container_state.containers.contains_key(trimmed) {
                return Err(EngineError {
                    code: ErrorCode::NotFound,
                    message: format!("Container '{trimmed}' not found"),

                    cause_chain: vec![],
                });
            }
            if seen.insert(trimmed.to_string()) {
                lane_container_ids.push(trimmed.to_string());
            }
        }
        if lane_container_ids.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "CreateArrangementSerial requires at least one non-empty container id"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let arrangement_id = arrangement_id
            .map(|v| v.trim().to_string())
            .filter(|v| !v.is_empty())
            .unwrap_or_else(|| self.next_arrangement_id());
        if self
            .state
            .container_state
            .arrangements
            .contains_key(&arrangement_id)
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Arrangement '{arrangement_id}' already exists"),

                cause_chain: vec![],
            });
        }
        let arrangement = Arrangement {
            arrangement_id: arrangement_id.clone(),
            mode: ArrangementMode::Serial,
            name: name.map(|v| v.trim().to_string()).filter(|v| !v.is_empty()),
            lane_container_ids,
            ladders: Self::normalize_serial_gel_ladders_owned(ladders),
            lane_role_labels: Self::normalize_arrangement_lane_role_labels(
                &container_ids
                    .iter()
                    .map(|id| id.trim().to_string())
                    .filter(|id| !id.is_empty())
                    .collect::<Vec<_>>(),
                lane_role_labels,
            ),
            default_rack_id: None,
            created_by_op: created_by_op.map(ToString::to_string),
            created_at_unix_ms: Self::now_unix_ms(),
        };
        self.state
            .container_state
            .arrangements
            .insert(arrangement_id.clone(), arrangement);
        if let Err(err) = self.create_rack_from_arrangement(
            &arrangement_id,
            None,
            None,
            None,
            created_by_op,
            true,
        ) {
            self.state
                .container_state
                .arrangements
                .remove(&arrangement_id);
            return Err(err);
        }
        Ok(arrangement_id)
    }

    pub(super) fn create_rack_from_arrangement(
        &mut self,
        arrangement_id: &str,
        rack_id: Option<String>,
        name: Option<String>,
        profile: Option<RackProfileKind>,
        created_by_op: Option<&str>,
        set_as_default: bool,
    ) -> Result<String, EngineError> {
        let arrangement_id = arrangement_id.trim();
        if arrangement_id.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "arrangement_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let arrangement = self
            .state
            .container_state
            .arrangements
            .get(arrangement_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Arrangement '{arrangement_id}' not found"),

                cause_chain: vec![],
            })?;
        let payload = self.arrangement_rack_payload(arrangement_id)?;
        let profile_kind = match profile {
            Some(profile) => {
                if payload.len() > profile.capacity() {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Rack profile '{}' cannot fit arrangement '{}' with {} occupied positions",
                            profile.as_str(),
                            arrangement_id,
                            payload.len()
                        ),

                        cause_chain: vec![],
                    });
                }
                profile
            }
            None => Self::choose_smallest_rack_profile_for_slots(
                payload.len(),
                arrangement.mode == ArrangementMode::Plate,
            )?,
        };
        let rack_id = rack_id
            .map(|value| value.trim().to_string())
            .filter(|value| !value.is_empty())
            .unwrap_or_else(|| self.next_rack_id());
        if self.state.container_state.racks.contains_key(&rack_id) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Rack '{rack_id}' already exists"),

                cause_chain: vec![],
            });
        }
        let profile_snapshot = RackProfileSnapshot::from_kind(profile_kind);
        let placements = payload
            .into_iter()
            .enumerate()
            .map(|(order_index, (occupant, role_label))| {
                Ok(RackPlacementEntry {
                    coordinate: Self::rack_coordinate_from_index(&profile_snapshot, order_index)?,
                    occupant: Some(occupant),
                    arrangement_id: arrangement_id.to_string(),
                    order_index,
                    role_label,
                })
            })
            .collect::<Result<Vec<_>, EngineError>>()?;
        let rack_name = name
            .map(|value| value.trim().to_string())
            .filter(|value| !value.is_empty())
            .or_else(|| {
                arrangement
                    .name
                    .as_ref()
                    .map(|name| format!("Rack draft: {}", name.trim()))
            })
            .unwrap_or_else(|| format!("Rack draft: {arrangement_id}"));
        self.state.container_state.racks.insert(
            rack_id.clone(),
            Rack {
                rack_id: rack_id.clone(),
                name: rack_name,
                profile: profile_snapshot,
                placements,
                created_by_op: created_by_op.map(ToString::to_string),
                created_at_unix_ms: Self::now_unix_ms(),
                carrier_pitch_override_um: None,
            },
        );
        if set_as_default
            && let Some(arrangement) = self
                .state
                .container_state
                .arrangements
                .get_mut(arrangement_id)
        {
            arrangement.default_rack_id = Some(rack_id.clone());
        }
        Ok(rack_id)
    }

    pub(super) fn place_arrangement_on_rack(
        &mut self,
        arrangement_id: &str,
        rack_id: &str,
    ) -> Result<usize, EngineError> {
        let arrangement_id = arrangement_id.trim();
        let rack_id = rack_id.trim();
        if arrangement_id.is_empty() || rack_id.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "arrangement_id and rack_id must be non-empty".to_string(),

                cause_chain: vec![],
            });
        }
        let payload = self.arrangement_rack_payload(arrangement_id)?;
        let rack = self
            .state
            .container_state
            .racks
            .get_mut(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        if rack
            .placements
            .iter()
            .any(|entry| entry.arrangement_id == arrangement_id)
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack '{}' already contains arrangement '{}'",
                    rack_id, arrangement_id
                ),

                cause_chain: vec![],
            });
        }
        let start_index = rack.placements.len();
        let available_capacity =
            Self::rack_available_coordinates_in_fill_order(&rack.profile)?.len();
        if start_index + payload.len() > available_capacity {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack '{}' does not have enough free positions for arrangement '{}' (need {}, remaining {})",
                    rack_id,
                    arrangement_id,
                    payload.len(),
                    available_capacity.saturating_sub(start_index)
                ),

                cause_chain: vec![],
            });
        }
        for (offset, (occupant, role_label)) in payload.into_iter().enumerate() {
            rack.placements.push(RackPlacementEntry {
                coordinate: Self::rack_coordinate_from_index(&rack.profile, start_index + offset)?,
                occupant: Some(occupant),
                arrangement_id: arrangement_id.to_string(),
                order_index: offset,
                role_label,
            });
        }
        if let Some(arrangement) = self
            .state
            .container_state
            .arrangements
            .get_mut(arrangement_id)
        {
            arrangement
                .default_rack_id
                .get_or_insert_with(|| rack_id.to_string());
        }
        Ok(start_index)
    }

    pub(super) fn move_rack_placement(
        &mut self,
        rack_id: &str,
        from_coordinate: &str,
        to_coordinate: &str,
        move_block: bool,
    ) -> Result<(), EngineError> {
        let rack_id = rack_id.trim();
        let from_coordinate = from_coordinate.trim();
        let to_coordinate = to_coordinate.trim();
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let from_index = Self::rack_index_from_coordinate(&rack.profile, from_coordinate)?;
        let to_index = Self::rack_index_from_coordinate(&rack.profile, to_coordinate)?;
        let mut ordered = self.sorted_rack_placements(&rack)?;
        let from_pos = ordered
            .iter()
            .position(|(idx, _)| *idx == from_index)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Rack '{}' has no occupied position at '{}'",
                    rack_id, from_coordinate
                ),

                cause_chain: vec![],
            })?;
        if move_block {
            let arrangement_id = ordered[from_pos].1.arrangement_id.clone();
            let selected_entries = ordered
                .iter()
                .filter(|(_, entry)| entry.arrangement_id == arrangement_id)
                .map(|(_, entry)| entry.clone())
                .collect::<Vec<_>>();
            let remaining = ordered
                .iter()
                .filter(|(_, entry)| entry.arrangement_id != arrangement_id)
                .map(|(idx, entry)| (*idx, entry.clone()))
                .collect::<Vec<_>>();
            let insertion_index =
                Self::rack_block_insertion_index_after_target(&remaining, to_index);
            let mut reflowed = Vec::with_capacity(selected_entries.len() + remaining.len());
            reflowed.extend(
                remaining[..insertion_index]
                    .iter()
                    .map(|(_, entry)| entry.clone()),
            );
            reflowed.extend(selected_entries);
            reflowed.extend(
                remaining[insertion_index..]
                    .iter()
                    .map(|(_, entry)| entry.clone()),
            );
            let ordered = reflowed.into_iter().enumerate().collect::<Vec<_>>();
            return self.reflow_ordered_rack_entries(rack_id, &rack.profile, ordered);
        } else {
            let arrangement_id = ordered[from_pos].1.arrangement_id.clone();
            let target_pos = ordered
                .iter()
                .position(|(idx, _)| *idx == to_index)
                .ok_or_else(|| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Sample moves must target an occupied coordinate within arrangement block '{}'",
                        arrangement_id
                    ),

                    cause_chain: vec![],})?;
            let block_positions = ordered
                .iter()
                .enumerate()
                .filter_map(|(pos, (_, entry))| {
                    if entry.arrangement_id == arrangement_id {
                        Some(pos)
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>();
            let block_start = *block_positions.first().unwrap_or(&from_pos);
            let block_end = *block_positions.last().unwrap_or(&from_pos);
            if target_pos < block_start || target_pos > block_end {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Sample moves must stay within arrangement block '{}'",
                        arrangement_id
                    ),

                    cause_chain: vec![],
                });
            }
            let mut block_entries = ordered[block_start..=block_end]
                .iter()
                .map(|(_, entry)| entry.clone())
                .collect::<Vec<_>>();
            let local_from = from_pos - block_start;
            let local_to = target_pos - block_start;
            let moved = block_entries.remove(local_from);
            block_entries.insert(local_to, moved);
            for (offset, entry) in block_entries.into_iter().enumerate() {
                ordered[block_start + offset].1 = entry;
            }
        }
        self.reflow_ordered_rack_entries(rack_id, &rack.profile, ordered)
    }

    fn rack_selected_arrangement_ids_in_order(
        ordered: &[(usize, RackPlacementEntry)],
        requested_arrangement_ids: &[String],
    ) -> Vec<String> {
        let requested = requested_arrangement_ids
            .iter()
            .map(|value| value.trim())
            .filter(|value| !value.is_empty())
            .collect::<HashSet<_>>();
        let mut seen = HashSet::new();
        let mut out = Vec::new();
        for (_, entry) in ordered {
            if requested.contains(entry.arrangement_id.as_str())
                && seen.insert(entry.arrangement_id.clone())
            {
                out.push(entry.arrangement_id.clone());
            }
        }
        out
    }

    fn rack_block_insertion_index(
        remaining: &[(usize, RackPlacementEntry)],
        target_index: usize,
    ) -> usize {
        let mut idx = 0usize;
        while idx < remaining.len() {
            let block_start_index = remaining[idx].0;
            if target_index <= block_start_index {
                return idx;
            }
            let arrangement_id = remaining[idx].1.arrangement_id.clone();
            while idx < remaining.len() && remaining[idx].1.arrangement_id == arrangement_id {
                idx += 1;
            }
        }
        remaining.len()
    }

    fn rack_block_insertion_index_after_target(
        remaining: &[(usize, RackPlacementEntry)],
        target_index: usize,
    ) -> usize {
        let mut idx = 0usize;
        while idx < remaining.len() {
            let block_start_index = remaining[idx].0;
            if target_index < block_start_index {
                return idx;
            }
            let arrangement_id = remaining[idx].1.arrangement_id.clone();
            let mut block_end_index = block_start_index;
            while idx < remaining.len() && remaining[idx].1.arrangement_id == arrangement_id {
                block_end_index = remaining[idx].0;
                idx += 1;
            }
            if target_index <= block_end_index {
                return idx;
            }
        }
        remaining.len()
    }

    fn rack_group_insertion_index_within_block(local_to: usize, remaining_len: usize) -> usize {
        local_to.min(remaining_len)
    }

    fn reflow_ordered_rack_entries(
        &mut self,
        rack_id: &str,
        profile: &RackProfileSnapshot,
        ordered: Vec<(usize, RackPlacementEntry)>,
    ) -> Result<(), EngineError> {
        let mut reflowed = ordered
            .into_iter()
            .map(|(_, entry)| entry)
            .collect::<Vec<_>>();
        let mut order_by_arrangement: HashMap<String, usize> = HashMap::new();
        for entry in &mut reflowed {
            let next = order_by_arrangement
                .entry(entry.arrangement_id.clone())
                .and_modify(|idx| *idx += 1)
                .or_insert(0usize);
            entry.order_index = *next;
        }
        Self::reflow_rack_placements(profile, &mut reflowed)?;
        if let Some(target_rack) = self.state.container_state.racks.get_mut(rack_id) {
            target_rack.placements = reflowed;
        }
        Ok(())
    }

    pub(super) fn move_rack_samples(
        &mut self,
        rack_id: &str,
        from_coordinates: &[String],
        to_coordinate: &str,
    ) -> Result<(), EngineError> {
        let rack_id = rack_id.trim();
        let to_coordinate = to_coordinate.trim();
        if from_coordinates.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Rack sample move requires at least one source coordinate".to_string(),

                cause_chain: vec![],
            });
        }
        let requested_coordinates = from_coordinates
            .iter()
            .map(|value| value.trim())
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string())
            .collect::<BTreeSet<_>>();
        if requested_coordinates.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Rack sample move requires non-empty source coordinates".to_string(),

                cause_chain: vec![],
            });
        }
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let ordered = self.sorted_rack_placements(&rack)?;
        let selected = ordered
            .iter()
            .filter_map(|(index, entry)| {
                if requested_coordinates.contains(entry.coordinate.as_str()) {
                    Some((*index, entry.clone()))
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        if selected.len() != requested_coordinates.len() {
            let found = selected
                .iter()
                .map(|(_, entry)| entry.coordinate.clone())
                .collect::<BTreeSet<_>>();
            let missing = requested_coordinates
                .difference(&found)
                .cloned()
                .collect::<Vec<_>>();
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Rack '{}' does not contain requested sample coordinate(s): {}",
                    rack_id,
                    missing.join(", ")
                ),

                cause_chain: vec![],
            });
        }
        let arrangement_id = selected
            .first()
            .map(|(_, entry)| entry.arrangement_id.clone())
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Rack '{}' does not contain requested sample coordinates",
                    rack_id
                ),

                cause_chain: vec![],
            })?;
        if selected
            .iter()
            .any(|(_, entry)| entry.arrangement_id != arrangement_id)
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Multi-sample rack moves must stay within one arrangement block"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let to_index = Self::rack_index_from_coordinate(&rack.profile, to_coordinate)?;
        let target_pos = ordered
            .iter()
            .position(|(index, _)| *index == to_index)
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Multi-sample moves must target an occupied coordinate within arrangement block '{}'",
                    arrangement_id
                ),

                cause_chain: vec![],})?;
        let block_positions = ordered
            .iter()
            .enumerate()
            .filter_map(|(pos, (_, entry))| {
                if entry.arrangement_id == arrangement_id {
                    Some(pos)
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        let from_pos = ordered
            .iter()
            .position(|(index, _)| *index == selected[0].0)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Rack '{}' does not contain requested sample coordinates",
                    rack_id
                ),

                cause_chain: vec![],
            })?;
        let block_start = *block_positions.first().unwrap_or(&from_pos);
        let block_end = *block_positions.last().unwrap_or(&from_pos);
        if target_pos < block_start || target_pos > block_end {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Multi-sample moves must stay within arrangement block '{}'",
                    arrangement_id
                ),

                cause_chain: vec![],
            });
        }
        let mut block_entries = ordered[block_start..=block_end]
            .iter()
            .map(|(_, entry)| entry.clone())
            .collect::<Vec<_>>();
        let selected_local_positions = selected
            .iter()
            .filter_map(|(index, _)| {
                ordered[block_start..=block_end]
                    .iter()
                    .position(|(candidate_index, _)| candidate_index == index)
            })
            .collect::<Vec<_>>();
        let selected_local_set = selected_local_positions
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let selected_entries = block_entries
            .iter()
            .enumerate()
            .filter_map(|(idx, entry)| {
                if selected_local_set.contains(&idx) {
                    Some(entry.clone())
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        let remaining_entries = block_entries
            .drain(..)
            .enumerate()
            .filter_map(|(idx, entry)| {
                if selected_local_set.contains(&idx) {
                    None
                } else {
                    Some(entry)
                }
            })
            .collect::<Vec<_>>();
        let local_to = target_pos - block_start;
        let insertion_index =
            Self::rack_group_insertion_index_within_block(local_to, remaining_entries.len());
        let mut reordered_block = Vec::with_capacity(block_end - block_start + 1);
        reordered_block.extend(remaining_entries[..insertion_index].iter().cloned());
        reordered_block.extend(selected_entries);
        reordered_block.extend(remaining_entries[insertion_index..].iter().cloned());
        let mut reordered = ordered;
        for (offset, entry) in reordered_block.into_iter().enumerate() {
            reordered[block_start + offset].1 = entry;
        }
        self.reflow_ordered_rack_entries(rack_id, &rack.profile, reordered)
    }

    pub(super) fn move_rack_arrangement_blocks(
        &mut self,
        rack_id: &str,
        arrangement_ids: &[String],
        to_coordinate: &str,
    ) -> Result<(), EngineError> {
        let rack_id = rack_id.trim();
        let to_coordinate = to_coordinate.trim();
        if arrangement_ids.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Rack block move requires at least one arrangement id".to_string(),

                cause_chain: vec![],
            });
        }
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let to_index = Self::rack_index_from_coordinate(&rack.profile, to_coordinate)?;
        let ordered = self.sorted_rack_placements(&rack)?;
        let selected_arrangement_ids =
            Self::rack_selected_arrangement_ids_in_order(&ordered, arrangement_ids);
        if selected_arrangement_ids.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Rack '{}' does not contain any of the requested arrangement blocks",
                    rack_id
                ),

                cause_chain: vec![],
            });
        }
        let selected_id_set = selected_arrangement_ids
            .iter()
            .cloned()
            .collect::<HashSet<_>>();
        let selected_entries = ordered
            .iter()
            .filter(|(_, entry)| selected_id_set.contains(&entry.arrangement_id))
            .map(|(_, entry)| entry.clone())
            .collect::<Vec<_>>();
        let remaining = ordered
            .iter()
            .filter(|(_, entry)| !selected_id_set.contains(&entry.arrangement_id))
            .map(|(idx, entry)| (*idx, entry.clone()))
            .collect::<Vec<_>>();
        let insertion_index = Self::rack_block_insertion_index(&remaining, to_index);
        let mut reflowed = Vec::with_capacity(selected_entries.len() + remaining.len());
        reflowed.extend(
            remaining[..insertion_index]
                .iter()
                .map(|(_, entry)| entry.clone()),
        );
        reflowed.extend(selected_entries);
        reflowed.extend(
            remaining[insertion_index..]
                .iter()
                .map(|(_, entry)| entry.clone()),
        );
        let ordered = reflowed.into_iter().enumerate().collect::<Vec<_>>();
        self.reflow_ordered_rack_entries(rack_id, &rack.profile, ordered)
    }

    pub(super) fn set_rack_carrier_pitch(
        &mut self,
        rack_id: &str,
        pitch_um: Option<u32>,
    ) -> Result<(), EngineError> {
        if !self.state.container_state.racks.contains_key(rack_id) {
            return Err(EngineError::new(
                ErrorCode::NotFound,
                format!("Rack '{rack_id}' not found"),
            ));
        }
        if let Some(pitch_um) = pitch_um {
            use gentle_protocol::labware::{
                RackTubeSupportMode, TubeProfileId, derive_compact_tube_carrier_geometry,
                tube_profile,
            };
            let profiles = [
                TubeProfileId::EppendorfSafeLock15ml,
                TubeProfileId::EppendorfSafeLock20ml,
            ]
            .map(tube_profile);
            // Rack state has no support mode: admit the less restrictive collar
            // layout here; each export revalidates its selected support mode.
            derive_compact_tube_carrier_geometry(
                &profiles,
                RackTubeSupportMode::CollarSeated,
                f64::from(pitch_um) / 1000.0,
            )
            .map_err(EngineError::invalid_input)?;
        }
        self.state
            .container_state
            .racks
            .get_mut(rack_id)
            .unwrap()
            .carrier_pitch_override_um = pitch_um;
        Ok(())
    }

    pub(super) fn set_rack_profile(
        &mut self,
        rack_id: &str,
        profile: RackProfileKind,
    ) -> Result<(), EngineError> {
        if profile == RackProfileKind::Custom {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Use SetRackProfileCustom for custom row/column rack dimensions"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let existing_rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let mut new_profile = RackProfileSnapshot::from_kind(profile);
        new_profile.fill_direction = existing_rack.profile.fill_direction;
        new_profile.blocked_coordinates = Self::normalized_blocked_coordinates_for_profile(
            &new_profile,
            &existing_rack.profile.blocked_coordinates,
            true,
        )?;
        self.reproject_rack_with_profile(rack_id, new_profile)
    }

    pub(super) fn set_rack_profile_custom(
        &mut self,
        rack_id: &str,
        rows: usize,
        columns: usize,
    ) -> Result<(), EngineError> {
        Self::validate_custom_rack_profile_dimensions(rows, columns)?;
        let existing_rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let mut new_profile = RackProfileSnapshot::custom(rows, columns);
        new_profile.fill_direction = existing_rack.profile.fill_direction;
        new_profile.blocked_coordinates = Self::normalized_blocked_coordinates_for_profile(
            &new_profile,
            &existing_rack.profile.blocked_coordinates,
            true,
        )?;
        self.reproject_rack_with_profile(rack_id, new_profile)
    }

    fn rack_template_blocked_coordinates(
        profile: &RackProfileSnapshot,
        template: RackAuthoringTemplate,
    ) -> Result<Vec<String>, EngineError> {
        Self::validate_custom_rack_profile_dimensions(profile.rows, profile.columns)?;
        match template {
            RackAuthoringTemplate::BenchRows | RackAuthoringTemplate::PlateColumns => Ok(vec![]),
            RackAuthoringTemplate::PlateEdgeAvoidance => {
                if profile.rows < 3 || profile.columns < 3 {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Rack template '{}' requires at least a 3x3 profile, found {}x{}",
                            template.as_str(),
                            profile.rows,
                            profile.columns
                        ),

                        cause_chain: vec![],
                    });
                }
                let mut blocked = Vec::new();
                match profile.fill_direction {
                    RackFillDirection::RowMajor => {
                        for row in 0..profile.rows {
                            for column in 0..profile.columns {
                                if row == 0
                                    || row + 1 == profile.rows
                                    || column == 0
                                    || column + 1 == profile.columns
                                {
                                    blocked.push(Self::rack_coordinate_from_row_column(
                                        profile, row, column,
                                    )?);
                                }
                            }
                        }
                    }
                    RackFillDirection::ColumnMajor => {
                        for column in 0..profile.columns {
                            for row in 0..profile.rows {
                                if row == 0
                                    || row + 1 == profile.rows
                                    || column == 0
                                    || column + 1 == profile.columns
                                {
                                    blocked.push(Self::rack_coordinate_from_row_column(
                                        profile, row, column,
                                    )?);
                                }
                            }
                        }
                    }
                }
                Self::normalized_blocked_coordinates_for_profile(profile, &blocked, false)
            }
        }
    }

    pub(super) fn apply_rack_template(
        &mut self,
        rack_id: &str,
        template: RackAuthoringTemplate,
    ) -> Result<(), EngineError> {
        let existing_rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let mut new_profile = existing_rack.profile.clone();
        new_profile.fill_direction = match template {
            RackAuthoringTemplate::BenchRows => RackFillDirection::RowMajor,
            RackAuthoringTemplate::PlateColumns | RackAuthoringTemplate::PlateEdgeAvoidance => {
                RackFillDirection::ColumnMajor
            }
        };
        new_profile.blocked_coordinates =
            Self::rack_template_blocked_coordinates(&new_profile, template)?;
        self.reproject_rack_with_profile(rack_id, new_profile)
    }

    pub(super) fn set_rack_fill_direction(
        &mut self,
        rack_id: &str,
        fill_direction: RackFillDirection,
    ) -> Result<(), EngineError> {
        let existing_rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let mut new_profile = existing_rack.profile.clone();
        new_profile.fill_direction = fill_direction;
        new_profile.blocked_coordinates = Self::normalized_blocked_coordinates_for_profile(
            &new_profile,
            &new_profile.blocked_coordinates,
            false,
        )?;
        self.reproject_rack_with_profile(rack_id, new_profile)
    }

    pub(super) fn set_rack_blocked_coordinates(
        &mut self,
        rack_id: &str,
        blocked_coordinates: Vec<String>,
    ) -> Result<(), EngineError> {
        let existing_rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let mut new_profile = existing_rack.profile.clone();
        new_profile.blocked_coordinates = Self::normalized_blocked_coordinates_for_profile(
            &new_profile,
            &blocked_coordinates,
            false,
        )?;
        self.reproject_rack_with_profile(rack_id, new_profile)
    }

    fn xml_escape(raw: &str) -> String {
        raw.replace('&', "&amp;")
            .replace('<', "&lt;")
            .replace('>', "&gt;")
            .replace('"', "&quot;")
            .replace('\'', "&apos;")
    }

    fn rack_arrangement_display_name(&self, arrangement_id: &str) -> String {
        self.state
            .container_state
            .arrangements
            .get(arrangement_id)
            .and_then(|arrangement| arrangement.name.clone())
            .filter(|name| !name.trim().is_empty())
            .unwrap_or_else(|| arrangement_id.to_string())
    }

    fn scoped_rack_entries(
        &self,
        rack: &Rack,
        arrangement_id: Option<&str>,
    ) -> Result<Vec<RackPlacementEntry>, EngineError> {
        Self::validate_custom_rack_profile_dimensions(rack.profile.rows, rack.profile.columns)?;
        let arrangement_filter = arrangement_id
            .map(str::trim)
            .filter(|value| !value.is_empty());
        let rows = self
            .sorted_rack_placements(rack)?
            .into_iter()
            .map(|(_, entry)| entry)
            .filter(|entry| {
                arrangement_filter
                    .map(|arrangement_id| entry.arrangement_id == arrangement_id)
                    .unwrap_or(true)
            })
            .collect::<Vec<_>>();
        Ok(rows)
    }

    fn rack_role_summary(role_labels: &[String]) -> String {
        const MAX_ROLES: usize = 4;
        if role_labels.is_empty() {
            return "-".to_string();
        }
        let mut labels = role_labels
            .iter()
            .map(|label| label.trim())
            .filter(|label| !label.is_empty())
            .map(|label| label.to_string())
            .collect::<Vec<_>>();
        labels.dedup();
        if labels.len() <= MAX_ROLES {
            labels.join(", ")
        } else {
            format!(
                "{}, +{} more",
                labels[..MAX_ROLES].join(", "),
                labels.len() - MAX_ROLES
            )
        }
    }

    fn truncate_rack_label_text(text: &str, max_chars: usize) -> String {
        if max_chars == 0 {
            return String::new();
        }
        let trimmed = text.trim();
        let chars = trimmed.chars().collect::<Vec<_>>();
        if chars.len() <= max_chars {
            return trimmed.to_string();
        }
        if max_chars <= 1 {
            return "…".to_string();
        }
        let keep = max_chars.saturating_sub(1);
        let mut out = chars.into_iter().take(keep).collect::<String>();
        out.push('…');
        out
    }

    fn wrap_rack_label_text(text: &str, max_chars: usize, max_lines: usize) -> Vec<String> {
        if max_chars == 0 || max_lines == 0 {
            return vec![];
        }
        let trimmed = text.trim();
        if trimmed.is_empty() {
            return vec![];
        }
        let words = trimmed.split_whitespace().collect::<Vec<_>>();
        if words.is_empty() {
            return vec![];
        }
        let mut lines = Vec::new();
        let mut current = String::new();
        let mut idx = 0usize;
        while idx < words.len() {
            let word = words[idx];
            let candidate = if current.is_empty() {
                word.to_string()
            } else {
                format!("{current} {word}")
            };
            if candidate.chars().count() <= max_chars {
                current = candidate;
                idx += 1;
                continue;
            }
            if current.is_empty() {
                lines.push(Self::truncate_rack_label_text(word, max_chars));
                idx += 1;
            } else {
                lines.push(current.clone());
                current.clear();
            }
            if lines.len() >= max_lines {
                return lines;
            }
        }
        if !current.is_empty() && lines.len() < max_lines {
            lines.push(current);
        }
        if idx < words.len()
            && let Some(last) = lines.last_mut()
        {
            *last = Self::truncate_rack_label_text(last, max_chars);
        }
        lines.truncate(max_lines);
        lines
    }

    fn build_rack_label_body_lines(
        &self,
        entry: &RackPlacementEntry,
        body_char_limit: usize,
        max_body_lines: usize,
    ) -> Vec<String> {
        if max_body_lines == 0 {
            return vec![];
        }
        let mut lines = vec![Self::truncate_rack_label_text(
            &format!("role {}", entry.role_label.trim()),
            body_char_limit,
        )];
        let push_if_room = |lines: &mut Vec<String>, text: String| {
            if lines.len() < max_body_lines {
                lines.push(text);
            }
        };
        match entry.occupant.as_ref() {
            Some(RackOccupant::Container { container_id }) => {
                if let Some(container) = self.state.container_state.containers.get(container_id) {
                    if container.members.len() > 1 {
                        push_if_room(
                            &mut lines,
                            Self::truncate_rack_label_text(
                                &format!("pool {} seqs", container.members.len()),
                                body_char_limit,
                            ),
                        );
                    } else if let Some(seq_id) = container.members.first() {
                        push_if_room(
                            &mut lines,
                            Self::truncate_rack_label_text(
                                &format!("seq {}", seq_id.trim()),
                                body_char_limit,
                            ),
                        );
                        if let Some(dna) = self.state.sequences.get(seq_id) {
                            let topology = if dna.is_circular() {
                                "circular"
                            } else {
                                "linear"
                            };
                            push_if_room(
                                &mut lines,
                                Self::truncate_rack_label_text(
                                    &format!("{} bp | {}", dna.len(), topology),
                                    body_char_limit,
                                ),
                            );
                        }
                    } else if let Some(name) = container
                        .name
                        .as_ref()
                        .filter(|name| !name.trim().is_empty())
                    {
                        push_if_room(
                            &mut lines,
                            Self::truncate_rack_label_text(name, body_char_limit),
                        );
                    }
                }
                push_if_room(
                    &mut lines,
                    Self::truncate_rack_label_text(container_id.trim(), body_char_limit),
                );
            }
            Some(RackOccupant::LadderReference { ladder_name }) => {
                let remaining = max_body_lines.saturating_sub(lines.len());
                for wrapped in Self::wrap_rack_label_text(
                    &format!("ladder {}", ladder_name.trim()),
                    body_char_limit,
                    remaining.max(1),
                ) {
                    if lines.len() >= max_body_lines {
                        break;
                    }
                    lines.push(wrapped);
                }
            }
            None => push_if_room(
                &mut lines,
                Self::truncate_rack_label_text("empty", body_char_limit),
            ),
        }
        lines.truncate(max_body_lines);
        lines
    }

    pub(crate) fn render_rack_labels_svg_text(
        &self,
        rack_id: &str,
        arrangement_id: Option<&str>,
        preset: RackLabelSheetPreset,
    ) -> Result<(String, usize), EngineError> {
        struct RackLabelSheetLayout {
            label_width: f32,
            label_height: f32,
            columns: usize,
            margin: f32,
            header_height: f32,
            header_font_size: usize,
            title_font_size: usize,
            body_font_size: usize,
            line_step: f32,
            corner_radius: f32,
            body_char_limit: usize,
            max_body_lines: usize,
        }
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let arrangement_filter = arrangement_id
            .map(str::trim)
            .filter(|value| !value.is_empty());
        let rows = self
            .sorted_rack_placements(rack)?
            .into_iter()
            .map(|(_, entry)| entry)
            .filter(|entry| {
                arrangement_filter
                    .map(|arrangement_id| entry.arrangement_id == arrangement_id)
                    .unwrap_or(true)
            })
            .collect::<Vec<_>>();
        if rows.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack '{}' has no placements matching the requested arrangement scope",
                    rack_id
                ),

                cause_chain: vec![],
            });
        }
        let layout = match preset {
            RackLabelSheetPreset::CompactCards => RackLabelSheetLayout {
                label_width: 280.0,
                label_height: 118.0,
                columns: 2,
                margin: 18.0,
                header_height: 28.0,
                header_font_size: 13,
                title_font_size: 15,
                body_font_size: 12,
                line_step: 14.0,
                corner_radius: 8.0,
                body_char_limit: 31,
                max_body_lines: 4,
            },
            RackLabelSheetPreset::PrintA4 => RackLabelSheetLayout {
                label_width: 178.0,
                label_height: 100.0,
                columns: 3,
                margin: 14.0,
                header_height: 24.0,
                header_font_size: 10,
                title_font_size: 12,
                body_font_size: 9,
                line_step: 11.0,
                corner_radius: 6.0,
                body_char_limit: 22,
                max_body_lines: 4,
            },
            RackLabelSheetPreset::WideCards => RackLabelSheetLayout {
                label_width: 520.0,
                label_height: 92.0,
                columns: 1,
                margin: 18.0,
                header_height: 28.0,
                header_font_size: 12,
                title_font_size: 14,
                body_font_size: 11,
                line_step: 12.0,
                corner_radius: 8.0,
                body_char_limit: 62,
                max_body_lines: 4,
            },
        };
        let svg_width = layout.margin * 2.0 + layout.columns as f32 * layout.label_width;
        let svg_height = layout.margin * 2.0
            + layout.header_height
            + rows.len().div_ceil(layout.columns) as f32 * layout.label_height;
        let rack_title = if rack.name.trim().is_empty() {
            rack.rack_id.clone()
        } else {
            format!("{} ({})", rack.name.trim(), rack.rack_id.trim())
        };
        let scope_label = arrangement_filter
            .map(|arrangement_id| {
                let arrangement_name = self.rack_arrangement_display_name(arrangement_id);
                format!("arrangement {}", arrangement_name.trim())
            })
            .unwrap_or_else(|| "whole rack".to_string());
        let header_text = Self::truncate_rack_label_text(
            &format!(
                "GENtle rack labels | {} | {} | {}",
                rack_title.trim(),
                scope_label.trim(),
                preset.as_str()
            ),
            match preset {
                RackLabelSheetPreset::CompactCards => 76,
                RackLabelSheetPreset::PrintA4 => 74,
                RackLabelSheetPreset::WideCards => 110,
            },
        );

        let mut svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{svg_width}\" height=\"{svg_height}\" viewBox=\"0 0 {svg_width} {svg_height}\" data-label-preset=\"{}\">",
            preset.as_str()
        );
        svg.push_str("<rect x=\"0\" y=\"0\" width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>");
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"{}\" font-weight=\"700\" fill=\"#173042\">{}</text>",
            layout.margin,
            layout.margin + layout.header_font_size as f32,
            layout.header_font_size,
            Self::xml_escape(&header_text)
        ));
        for (idx, entry) in rows.iter().enumerate() {
            let col = idx % layout.columns;
            let row = idx / layout.columns;
            let x = layout.margin + col as f32 * layout.label_width;
            let y = layout.margin + layout.header_height + row as f32 * layout.label_height;
            svg.push_str(&format!(
                "<rect x=\"{x}\" y=\"{y}\" width=\"{}\" height=\"{}\" rx=\"{}\" ry=\"{}\" fill=\"#f7fbfd\" stroke=\"#5d8aa8\" stroke-width=\"1.2\"/>",
                layout.label_width - 12.0,
                layout.label_height - 12.0,
                layout.corner_radius,
                layout.corner_radius
            ));
            let title = Self::truncate_rack_label_text(
                &format!("{} {}", rack.rack_id.trim(), entry.coordinate.trim()),
                layout.body_char_limit,
            );
            svg.push_str(&format!(
                "<text x=\"{}\" y=\"{}\" font-family=\"monospace\" font-size=\"{}\" font-weight=\"700\" fill=\"#173042\">{}</text>",
                x + 12.0,
                y + 24.0,
                layout.title_font_size,
                Self::xml_escape(&title)
            ));
            let body_lines = self.build_rack_label_body_lines(
                entry,
                layout.body_char_limit,
                layout.max_body_lines,
            );
            for (line_idx, line) in body_lines.iter().enumerate() {
                let line_y = y + 24.0 + (line_idx + 1) as f32 * layout.line_step;
                svg.push_str(&format!(
                    "<text x=\"{}\" y=\"{}\" font-family=\"monospace\" font-size=\"{}\" font-weight=\"400\" fill=\"#173042\">{}</text>",
                    x + 12.0,
                    line_y,
                    layout.body_font_size,
                    Self::xml_escape(line)
                ));
            }
        }
        svg.push_str("</svg>");
        Ok((svg, rows.len()))
    }

    pub(super) fn export_rack_labels_svg(
        &self,
        rack_id: &str,
        arrangement_id: Option<&str>,
        preset: RackLabelSheetPreset,
        path: &str,
    ) -> Result<usize, EngineError> {
        let (svg, count) = self.render_rack_labels_svg_text(rack_id, arrangement_id, preset)?;
        fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write rack labels SVG '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(count)
    }

    pub(super) fn export_rack_carrier_labels_svg(
        &self,
        rack_id: &str,
        arrangement_id: Option<&str>,
        template: RackPhysicalTemplateKind,
        preset: RackCarrierLabelPreset,
        path: &str,
    ) -> Result<(usize, RackPhysicalTemplateSpec), EngineError> {
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let spec = Self::rack_physical_template_spec(
            template,
            &rack.profile,
            rack.carrier_pitch_override_um,
        )?;
        let rows = self.scoped_rack_entries(rack, arrangement_id)?;
        if rows.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Rack '{}' has no placements matching the requested arrangement scope",
                    rack_id
                ),

                cause_chain: vec![],
            });
        }

        let mut arrangement_ids = Vec::new();
        let mut seen_arrangements = HashSet::new();
        for entry in &rows {
            if seen_arrangements.insert(entry.arrangement_id.clone()) {
                arrangement_ids.push(entry.arrangement_id.clone());
            }
        }
        let mut arrangement_summaries = Vec::new();
        for arrangement_id in &arrangement_ids {
            let arrangement_rows = rows
                .iter()
                .filter(|entry| entry.arrangement_id == *arrangement_id)
                .collect::<Vec<_>>();
            let start_coordinate = arrangement_rows
                .first()
                .map(|entry| entry.coordinate.clone())
                .unwrap_or_else(|| "-".to_string());
            let end_coordinate = arrangement_rows
                .last()
                .map(|entry| entry.coordinate.clone())
                .unwrap_or_else(|| "-".to_string());
            let role_labels = arrangement_rows
                .iter()
                .map(|entry| entry.role_label.clone())
                .collect::<Vec<_>>();
            let arrangement = self.state.container_state.arrangements.get(arrangement_id);
            arrangement_summaries.push((
                arrangement_id.clone(),
                self.rack_arrangement_display_name(arrangement_id),
                start_coordinate,
                end_coordinate,
                Self::rack_role_summary(&role_labels),
                arrangement.and_then(|arrangement| arrangement.created_by_op.clone()),
                arrangement_rows.len(),
            ));
        }

        let margin_mm = 4.0;
        let front_strip_width_mm = spec.overall_width_mm.max(48.0);
        let front_strip_height_mm = spec.front_label_strip_depth_mm.max(6.0);
        let module_card_width_mm = front_strip_width_mm.max(72.0);
        let module_card_height_mm = 22.0;
        let module_gap_mm = 4.0;
        let page_width_mm = module_card_width_mm + margin_mm * 2.0;
        let include_front_strip = !matches!(preset, RackCarrierLabelPreset::ModuleCardsOnly);
        let include_module_cards = !matches!(preset, RackCarrierLabelPreset::FrontStripOnly);
        let strip_section_height_mm = if include_front_strip {
            front_strip_height_mm + 6.0
        } else {
            0.0
        };
        let cards_section_height_mm = if include_module_cards {
            arrangement_summaries.len() as f32 * (module_card_height_mm + module_gap_mm)
        } else {
            0.0
        };
        let page_height_mm = margin_mm * 2.0 + strip_section_height_mm + cards_section_height_mm;
        let scope_label = if arrangement_summaries.len() == 1 {
            arrangement_summaries[0].1.clone()
        } else {
            format!("{} modules", arrangement_summaries.len())
        };
        let rack_title = if rack.name.trim().is_empty() {
            rack.rack_id.clone()
        } else {
            format!("{} ({})", rack.name.trim(), rack.rack_id.trim())
        };

        let mut svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.1}mm\" height=\"{:.1}mm\" viewBox=\"0 0 {:.1} {:.1}\" data-rack-carrier-template=\"{}\" data-rack-carrier-preset=\"{}\" data-rack-id=\"{}\">",
            page_width_mm,
            page_height_mm,
            page_width_mm,
            page_height_mm,
            spec.kind.as_str(),
            preset.as_str(),
            Self::xml_escape(&rack.rack_id)
        );
        svg.push_str("<rect x=\"0\" y=\"0\" width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>");
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"3.2\" font-weight=\"700\" fill=\"#173042\">GENtle carrier labels</text>",
            margin_mm,
            margin_mm - 0.6 + 3.2
        ));

        let strip_x = margin_mm;
        let strip_y = margin_mm + 4.8;
        if include_front_strip {
            svg.push_str(&format!(
                "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"1.5\" ry=\"1.5\" fill=\"#f8fafc\" stroke=\"#5d8aa8\" stroke-width=\"0.35\"/>",
                strip_x,
                strip_y,
                front_strip_width_mm,
                front_strip_height_mm
            ));
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"2.5\" font-weight=\"700\" fill=\"#173042\">{} | {}</text>",
                strip_x + 1.8,
                strip_y + front_strip_height_mm * 0.62,
                Self::xml_escape(&rack_title),
                Self::xml_escape(&scope_label)
            ));
            let total_scope_slots = rows.len().max(1) as f32;
            let mut chip_x = strip_x + 0.7;
            let chip_y = strip_y + front_strip_height_mm - 1.6;
            let chip_height = 1.0;
            for (arrangement_id, _, _, _, _, _, count) in &arrangement_summaries {
                let chip_width =
                    ((front_strip_width_mm - 1.4) * (*count as f32 / total_scope_slots)).max(2.0);
                svg.push_str(&format!(
                    "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"0.5\" ry=\"0.5\" fill=\"{}\" fill-opacity=\"0.88\"/>",
                    chip_x,
                    chip_y,
                    chip_width,
                    chip_height,
                    Self::rack_arrangement_color(arrangement_id)
                ));
                chip_x += chip_width;
            }
        }

        let mut card_y = strip_y + strip_section_height_mm;
        if include_module_cards {
            for (arrangement_id, label, start, end, role_summary, created_by_op, count) in
                &arrangement_summaries
            {
                svg.push_str(&format!(
                    "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"2.0\" ry=\"2.0\" fill=\"#f7fbfd\" stroke=\"{}\" stroke-width=\"0.6\"/>",
                    margin_mm,
                    card_y,
                    module_card_width_mm,
                    module_card_height_mm,
                    Self::rack_arrangement_color(arrangement_id)
                ));
                svg.push_str(&format!(
                    "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"3.4\" height=\"{:.1}\" rx=\"1.1\" ry=\"1.1\" fill=\"{}\" fill-opacity=\"0.92\"/>",
                    margin_mm + 1.2,
                    card_y + 1.2,
                    module_card_height_mm - 2.4,
                    Self::rack_arrangement_color(arrangement_id)
                ));
                svg.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"3.0\" font-weight=\"700\" fill=\"#173042\">{}</text>",
                    margin_mm + 6.0,
                    card_y + 5.2,
                    Self::xml_escape(label)
                ));
                svg.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"2.35\" fill=\"#334155\">rack={} | span={}..{} | slots={}</text>",
                    margin_mm + 6.0,
                    card_y + 9.6,
                    Self::xml_escape(&rack.rack_id),
                    Self::xml_escape(start),
                    Self::xml_escape(end),
                    count
                ));
                svg.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"2.25\" fill=\"#334155\">roles: {}</text>",
                    margin_mm + 6.0,
                    card_y + 13.8,
                    Self::xml_escape(role_summary)
                ));
                let origin_text = created_by_op
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .unwrap_or("-");
                svg.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"2.15\" fill=\"#475569\">template={} | preset={} | origin={}</text>",
                    margin_mm + 6.0,
                    card_y + 18.0,
                    spec.kind.as_str(),
                    preset.as_str(),
                    Self::xml_escape(origin_text)
                ));
                card_y += module_card_height_mm + module_gap_mm;
            }
        }
        Self::append_carrier_disclosures_svg(&mut svg, &spec);
        svg.push_str("</svg>");
        fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write rack carrier labels SVG '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok((arrangement_summaries.len() + 1, spec))
    }

    fn rack_physical_template_spec(
        template: RackPhysicalTemplateKind,
        profile: &RackProfileSnapshot,
        pitch_um: Option<u32>,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        if pitch_um.is_some()
            && !matches!(
                template,
                RackPhysicalTemplateKind::SafeLockTubeRackCollarSeated
                    | RackPhysicalTemplateKind::SafeLockTubeRackFloorSeated
            )
        {
            return Err(EngineError::invalid_input(
                "carrier_pitch_override_unsupported: clear the saved pitch before exporting another template",
            ));
        }
        Self::validate_custom_rack_profile_dimensions(profile.rows, profile.columns)?;
        let (
            family,
            pitch_x_mm,
            pitch_y_mm,
            opening_diameter_mm,
            inner_wall_mm,
            outer_wall_mm,
            floor_thickness_mm,
            rack_height_mm,
            edge_margin_mm,
            corner_radius_mm,
            front_top_clearance_mm,
            front_label_strip_depth_mm,
            front_label_strip_recess_mm,
        ) = match template {
            RackPhysicalTemplateKind::StoragePcrTubeRack => (
                RackPhysicalTemplateFamily::Storage,
                10.0,
                10.0,
                9.2,
                0.8,
                1.2,
                1.2,
                12.0,
                1.8,
                1.4,
                3.0,
                6.0,
                0.8,
            ),
            RackPhysicalTemplateKind::PipettingPcrTubeRack => (
                RackPhysicalTemplateFamily::Pipetting,
                14.0,
                14.0,
                9.2,
                4.8,
                2.4,
                2.0,
                18.0,
                4.0,
                2.4,
                5.0,
                8.0,
                1.2,
            ),
            RackPhysicalTemplateKind::SafeLockTubeRackCollarSeated => {
                return Self::safe_lock_carrier_spec(
                    template,
                    profile,
                    gentle_protocol::labware::RackTubeSupportMode::CollarSeated,
                    pitch_um,
                );
            }
            RackPhysicalTemplateKind::SafeLockTubeRackFloorSeated => {
                return Self::safe_lock_carrier_spec(
                    template,
                    profile,
                    gentle_protocol::labware::RackTubeSupportMode::FloorSeated,
                    pitch_um,
                );
            }
            RackPhysicalTemplateKind::PcrTube96PositionCarrier => {
                return Self::pcr96_carrier_spec(profile);
            }
            RackPhysicalTemplateKind::SafeLockStorageBoxDerived => {
                return Self::storage_box_spec(profile);
            }
            RackPhysicalTemplateKind::CellCulturePlate => {
                let (pitch_x_mm, pitch_y_mm, opening_diameter_mm, edge_margin_mm) =
                    match profile.kind {
                        RackProfileKind::Plate6 => (39.1, 39.1, 34.8, 9.2),
                        RackProfileKind::Plate12 => (26.0, 26.0, 22.1, 7.3),
                        RackProfileKind::Plate24 => (19.3, 19.3, 15.6, 6.4),
                        RackProfileKind::Plate48 => (13.0, 13.0, 11.0, 5.4),
                        RackProfileKind::Plate96 => (9.0, 9.0, 6.9, 4.6),
                        RackProfileKind::Plate384 => (4.5, 4.5, 3.6, 3.2),
                        RackProfileKind::SmallTube4x6 | RackProfileKind::Custom => {
                            (18.0, 18.0, 14.0, 5.0)
                        }
                    };
                (
                    RackPhysicalTemplateFamily::CellCulture,
                    pitch_x_mm,
                    pitch_y_mm,
                    opening_diameter_mm,
                    0.8,
                    1.0,
                    1.0,
                    4.0,
                    edge_margin_mm,
                    2.0,
                    4.0,
                    8.0,
                    0.8,
                )
            }
        };
        let overall_width_mm = if profile.columns == 0 {
            0.0
        } else {
            edge_margin_mm * 2.0
                + opening_diameter_mm
                + profile.columns.saturating_sub(1) as f32 * pitch_x_mm
        };
        let overall_depth_mm = if profile.rows == 0 {
            front_top_clearance_mm
        } else {
            front_top_clearance_mm
                + edge_margin_mm
                + opening_diameter_mm
                + profile.rows.saturating_sub(1) as f32 * pitch_y_mm
        };
        let container_format = match family {
            RackPhysicalTemplateFamily::Storage | RackPhysicalTemplateFamily::Pipetting => {
                "pcr_tube_0_2ml"
            }
            RackPhysicalTemplateFamily::CellCulture => "cell_culture_plate_well",
            RackPhysicalTemplateFamily::TubeRack | RackPhysicalTemplateFamily::StorageBox => {
                "eppendorf_safe_lock_1_5ml_or_2_0ml"
            }
        };
        Ok(RackPhysicalTemplateSpec {
            kind: template,
            family,
            container_format: container_format.to_string(),
            rows: profile.rows,
            columns: profile.columns,
            pitch_x_mm,
            pitch_y_mm,
            opening_diameter_mm,
            inner_wall_mm,
            outer_wall_mm,
            floor_thickness_mm,
            rack_height_mm,
            edge_margin_mm,
            corner_radius_mm,
            front_top_clearance_mm,
            front_label_strip_depth_mm,
            front_label_strip_recess_mm,
            overall_width_mm,
            overall_depth_mm,
            ..Default::default()
        })
    }

    fn safe_lock_carrier_spec(
        kind: RackPhysicalTemplateKind,
        profile: &RackProfileSnapshot,
        mode: gentle_protocol::labware::RackTubeSupportMode,
        pitch_um: Option<u32>,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        use gentle_protocol::labware::{TubeProfileId, derive_tube_carrier_geometry, tube_profile};
        let ids = vec![
            TubeProfileId::EppendorfSafeLock15ml,
            TubeProfileId::EppendorfSafeLock20ml,
        ];
        let profiles = ids.iter().copied().map(tube_profile).collect::<Vec<_>>();
        let geometry = if let Some(pitch_um) = pitch_um {
            gentle_protocol::labware::derive_compact_tube_carrier_geometry(
                &profiles,
                mode,
                f64::from(pitch_um) / 1000.0,
            )
        } else {
            derive_tube_carrier_geometry(&profiles, mode)
        }
        .map_err(|message| EngineError {
            code: ErrorCode::InvalidInput,
            message,
            cause_chain: vec![],
        })?;
        let pitch = geometry.pitch_mm as f32;
        let opening = geometry.opening_diameter_mm as f32;
        let edge = geometry.edge_margin_mm as f32;
        let front = 10.0;
        let compact_pitch = pitch_um.map(|value| f64::from(value) / 1000.0);
        let nonclaims = vec![
            "No verified physical fit or cap clearance; not a commercial rack replica".into(),
            "No material, sterility, freezer, ice, thermal or autoclave suitability".into(),
            match compact_pitch {
                Some(pitch) => format!("Compact spacing {pitch} mm overrides the conservative 20 mm side-view envelope; closed caps and hinges may collide; clearance is not checked"),
                None => "Conservative spacing from approximate side-view width, not a measured cap outline".into(),
            },
        ];
        let mut assumptions = vec![
            "RADIAL_CLEARANCE_COLLAR=0.15 mm; RADIAL_CLEARANCE_FLOOR=0.30 mm".into(),
            "MIN_COLLAR_LEDGE=0.20 mm; TIP_CLEARANCE=2.0 mm".into(),
            "CYLINDER_ENGAGEMENT=3.0 mm; COLLAR_TOP_MARGIN=5.0 mm".into(),
            "Floor-seated depth rounded strictly upward to a whole mm; floor=2.0 mm".into(),
            match compact_pitch {
                Some(pitch) => format!("compact pitch={pitch} mm; edge margin kept at the conservative value"),
                None => "pitch=20.0 mm conservative approximate side-view envelope; cap outline unmeasured".into(),
            },
            "front_top_clearance=10.0 mm; label strip depth=6.0 mm; recess=0.8 mm; corner radius=2.0 mm".into(),
        ];
        if compact_pitch.is_some() {
            assumptions.push("MIN_WEB=0.8 mm; COLLAR_GAP=0.5 mm".into());
        }
        Ok(RackPhysicalTemplateSpec {
            kind,
            family: RackPhysicalTemplateFamily::TubeRack,
            container_format: "eppendorf_safe_lock_1_5ml_or_2_0ml".into(),
            rows: profile.rows,
            columns: profile.columns,
            pitch_x_mm: pitch,
            pitch_y_mm: pitch,
            opening_diameter_mm: opening,
            inner_wall_mm: pitch - opening,
            outer_wall_mm: edge,
            floor_thickness_mm: 2.0,
            rack_height_mm: geometry.bore_depth_mm as f32 + 2.0,
            edge_margin_mm: edge,
            corner_radius_mm: 2.0,
            front_top_clearance_mm: front,
            front_label_strip_depth_mm: 6.0,
            front_label_strip_recess_mm: 0.8,
            overall_width_mm: 2.0 * edge + opening + (profile.columns - 1) as f32 * pitch,
            overall_depth_mm: front + edge + opening + (profile.rows - 1) as f32 * pitch,
            support_mode: Some(mode),
            tube_profiles: ids,
            geometry_basis: Some(
                if compact_pitch.is_some() {
                    "drawing_derived_unverified_compact"
                } else {
                    "drawing_derived_unverified"
                }
                .into(),
            ),
            nonclaims,
            assumptions,
            storage_box: None,
        })
    }

    fn storage_box_spec(
        profile: &RackProfileSnapshot,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        use gentle_protocol::labware::{
            RackTubeSupportMode, TubeProfileId, derive_storage_box_geometry, tube_profile,
        };
        let ids = vec![
            TubeProfileId::EppendorfSafeLock15ml,
            TubeProfileId::EppendorfSafeLock20ml,
        ];
        let profiles = ids.iter().copied().map(tube_profile).collect::<Vec<_>>();
        let geometry = derive_storage_box_geometry(&profiles, profile.rows, profile.columns)
            .map_err(EngineError::invalid_input)?;
        let opening = geometry.cell_width_mm as f32;
        let wall = geometry.wall_thickness_mm as f32;
        let pitch = geometry.pitch_mm as f32;
        Ok(RackPhysicalTemplateSpec {
            kind: RackPhysicalTemplateKind::SafeLockStorageBoxDerived,
            family: RackPhysicalTemplateFamily::StorageBox,
            container_format: "eppendorf_safe_lock_1_5ml_or_2_0ml".into(),
            rows: profile.rows, columns: profile.columns,
            pitch_x_mm: pitch, pitch_y_mm: pitch, opening_diameter_mm: opening,
            inner_wall_mm: geometry.divider_thickness_mm as f32, outer_wall_mm: wall,
            floor_thickness_mm: wall, rack_height_mm: geometry.exterior_height_mm as f32,
            edge_margin_mm: wall, front_top_clearance_mm: wall,
            overall_width_mm: 2.0 * wall + opening + (profile.columns - 1) as f32 * pitch,
            overall_depth_mm: 2.0 * wall + opening + (profile.rows - 1) as f32 * pitch,
            support_mode: Some(RackTubeSupportMode::FloorSeated), tube_profiles: ids,
            geometry_basis: Some("drawing_derived_unverified_storage_box".into()),
            nonclaims: vec![
                "GENtle-derived geometry, not a model of any commercial box".into(),
                "No freezer, ice, thermal, cardboard, material or lid-retention suitability".into(),
                "Closed caps and hinges at 11.35 mm pitch may collide: approximate closed side-view width is 20 mm; cap clearance is not checked".into(),
                "Snug fit is a design target, not a measured fit".into(),
            ],
            assumptions: vec![
                "RADIAL_CLEARANCE_SNUG=0.15 mm per side; BOX_DIVIDER_THICKNESS=1.2 mm (engineering choice above 1.15 mm collar-gap minimum)".into(),
                "BOX_WALL_THICKNESS=2.0 mm for outer walls and floor; BOX_LID_CLEARANCE=3.0 mm".into(),
                "LID_FIT_CLEARANCE=0.3 mm per side; LID_TOP_THICKNESS=2.0 mm; LID_SKIRT_HEIGHT=8.0 mm".into(),
                "closed_height is ApproximateDrawing (ca.), not a measured closed-cap envelope".into(),
                "Divider height reuses validated floor-seated bore depth; dividers end below the collar".into(),
            ],
            storage_box: Some(geometry), ..Default::default()
        })
    }

    fn pcr96_carrier_spec(
        profile: &RackProfileSnapshot,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        use gentle_protocol::labware::{
            RackTubeSupportMode, TubeProfileId, derive_pcr96_carrier_geometry, tube_profile,
        };
        let id = TubeProfileId::EppendorfPcrTube02ml;
        let geometry =
            derive_pcr96_carrier_geometry(&tube_profile(id), profile.rows, profile.columns)
                .map_err(|message| EngineError {
                    code: ErrorCode::InvalidInput,
                    message,
                    cause_chain: vec![],
                })?;
        let opening = geometry.opening_diameter_mm as f32;
        Ok(RackPhysicalTemplateSpec {
            kind: RackPhysicalTemplateKind::PcrTube96PositionCarrier,
            family: RackPhysicalTemplateFamily::TubeRack,
            container_format: id.as_str().into(), rows: 8, columns: 12,
            pitch_x_mm: 9.0, pitch_y_mm: 9.0, opening_diameter_mm: opening,
            inner_wall_mm: 9.0 - opening, outer_wall_mm: 2.0,
            floor_thickness_mm: 2.0, rack_height_mm: geometry.bore_depth_mm as f32 + 2.0,
            edge_margin_mm: 14.38 - opening / 2.0, corner_radius_mm: 2.0,
            front_top_clearance_mm: 11.24 - opening / 2.0,
            front_label_strip_depth_mm: 6.0, front_label_strip_recess_mm: 0.8,
            overall_width_mm: 127.76, overall_depth_mm: 85.48,
            support_mode: Some(RackTubeSupportMode::FloorSeated), tube_profiles: vec![id],
            geometry_basis: Some("drawing_derived_unverified".into()),
            nonclaims: vec![
                "No verified fit or cap clearance; not a 96-well plate or thermocycler block".into(),
                "No thermal contact or fit with any commercial rack or plate holder".into(),
                "No material, sterility, freezer, ice or autoclave suitability".into(),
            ],
            assumptions: vec![
                "RADIAL_CLEARANCE_FLOOR=0.30 mm; CYLINDER_ENGAGEMENT=3.0 mm; COLLAR_TOP_MARGIN=5.0 mm".into(),
                "Maximum upper body diameter=6.0 mm, not just 5.8-mm lower cylinder; opening=6.6 mm".into(),
                "Bore rounded strictly upward to 13.0 mm; floor=2.0 mm; height=15.0 mm".into(),
                "9.0-mm cap/strip spacing is a format assumption, not checked for this tube; no closed-cap envelope is documented".into(),
                "Nominal ANSI/SLAS 1-2004 footprint and 4-2004 well positions only, not full standard compliance".into(),
                "front clearance=7.94 mm; strip depth=6.0 mm; recess=0.8 mm; corner radius=2.0 mm".into(),
            ],
            storage_box: None,
        })
    }

    fn append_carrier_disclosures_svg(svg: &mut String, spec: &RackPhysicalTemplateSpec) {
        if spec.support_mode.is_none() {
            return;
        }
        let text = format!(
            "{}; {}; assumptions: {}",
            spec.geometry_basis
                .as_deref()
                .unwrap_or("drawing_derived_unverified"),
            spec.nonclaims.join("; "),
            spec.assumptions.join("; ")
        );
        let escaped = Self::xml_escape(&text);
        svg.push_str(&format!("<desc>{escaped}</desc><text x=\"2\" y=\"3\" font-size=\"2\">Drawing-derived; unverified fit/material/temperature</text>"));
        if spec.storage_box.is_some() {
            svg.push_str(
                "<text x=\"2\" y=\"6\" font-size=\"2\">Square cells drawn as round markers</text>",
            );
        }
    }

    fn rack_arrangement_color(arrangement_id: &str) -> &'static str {
        const PALETTE: [&str; 8] = [
            "#0f766e", "#2563eb", "#9333ea", "#ca8a04", "#c2410c", "#be123c", "#0369a1", "#4d7c0f",
        ];
        let mut hasher = DefaultHasher::new();
        arrangement_id.hash(&mut hasher);
        let idx = (hasher.finish() as usize) % PALETTE.len();
        PALETTE[idx]
    }

    fn rack_physical_hole_center_mm(
        spec: &RackPhysicalTemplateSpec,
        row: usize,
        column: usize,
    ) -> (f32, f32) {
        (
            spec.edge_margin_mm + spec.opening_diameter_mm * 0.5 + column as f32 * spec.pitch_x_mm,
            spec.front_top_clearance_mm
                + spec.opening_diameter_mm * 0.5
                + row as f32 * spec.pitch_y_mm,
        )
    }

    fn rack_compact_display_label(label: &str, max_chars: usize) -> String {
        let trimmed = label.trim();
        if trimmed.is_empty() {
            return "-".to_string();
        }
        let char_count = trimmed.chars().count();
        if char_count <= max_chars || max_chars <= 1 {
            return trimmed.to_string();
        }
        let keep = max_chars.saturating_sub(1);
        format!("{}…", trimmed.chars().take(keep).collect::<String>())
    }

    fn rack_hero_placement_label(&self, entry: &RackPlacementEntry) -> String {
        let fallback = entry.role_label.trim();
        match entry.occupant.as_ref() {
            Some(RackOccupant::Container { container_id }) => self
                .state
                .container_state
                .containers
                .get(container_id)
                .and_then(|container| {
                    container.members.first().and_then(|seq_id| {
                        self.state
                            .sequences
                            .get(seq_id)
                            .and_then(|dna| dna.name().as_ref())
                    })
                })
                .or_else(|| {
                    self.state
                        .container_state
                        .containers
                        .get(container_id)
                        .and_then(|container| container.name.as_ref())
                })
                .map(|name| name.trim())
                .filter(|name| !name.is_empty() && *name != "Inline sequence")
                .or_else(|| {
                    if fallback.is_empty() {
                        None
                    } else {
                        Some(fallback)
                    }
                })
                .unwrap_or(container_id.trim())
                .to_string(),
            Some(RackOccupant::LadderReference { ladder_name }) => format!("ladder {ladder_name}"),
            None => {
                if fallback.is_empty() {
                    "empty".to_string()
                } else {
                    fallback.to_string()
                }
            }
        }
    }

    fn export_rack_physical_svg_string(
        &self,
        rack: &Rack,
        spec: &RackPhysicalTemplateSpec,
    ) -> Result<String, EngineError> {
        let placements = self.sorted_rack_placements(rack)?;
        let mut placements_by_coordinate = HashMap::new();
        for (_, entry) in &placements {
            placements_by_coordinate.insert(entry.coordinate.clone(), entry.clone());
        }
        let blocked = rack
            .profile
            .blocked_coordinates
            .iter()
            .cloned()
            .collect::<HashSet<_>>();
        let mut arrangement_legend = Vec::new();
        let mut seen_arrangements = HashSet::new();
        for (_, entry) in &placements {
            if seen_arrangements.insert(entry.arrangement_id.clone()) {
                let label = self
                    .state
                    .container_state
                    .arrangements
                    .get(&entry.arrangement_id)
                    .and_then(|arrangement| arrangement.name.clone())
                    .filter(|name| !name.trim().is_empty())
                    .unwrap_or_else(|| entry.arrangement_id.clone());
                arrangement_legend.push((
                    entry.arrangement_id.clone(),
                    label,
                    Self::rack_arrangement_color(&entry.arrangement_id).to_string(),
                ));
            }
        }
        let legend_height = if arrangement_legend.is_empty() {
            0.0
        } else {
            5.0 + arrangement_legend.len() as f32 * 4.5
        };
        let header_height = 16.0 + legend_height;
        let footer_height = 8.0;
        let rack_x = 2.0;
        let rack_y = header_height;
        let svg_width = spec.overall_width_mm + 4.0;
        let svg_height = header_height + spec.overall_depth_mm + footer_height;
        let mut svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.1}mm\" height=\"{:.1}mm\" viewBox=\"0 0 {:.1} {:.1}\" data-rack-physical-template=\"{}\" data-rack-id=\"{}\">",
            svg_width,
            svg_height,
            svg_width,
            svg_height,
            spec.kind.as_str(),
            Self::xml_escape(&rack.rack_id)
        );
        svg.push_str("<rect x=\"0\" y=\"0\" width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>");
        svg.push_str(&format!(
            "<text x=\"2\" y=\"6\" font-family=\"monospace\" font-size=\"4.2\" font-weight=\"700\" fill=\"#0f172a\">GENtle rack fabrication sketch</text><text x=\"2\" y=\"10.5\" font-family=\"monospace\" font-size=\"3.2\" fill=\"#334155\">rack={} | template={} | family={} | format={} | profile={}x{}</text>",
            Self::xml_escape(&rack.rack_id),
            spec.kind.as_str(),
            spec.family.as_str(),
            Self::xml_escape(&spec.container_format),
            spec.rows,
            spec.columns
        ));
        let mut legend_y = 15.0;
        if !arrangement_legend.is_empty() {
            for (_, label, color) in &arrangement_legend {
                svg.push_str(&format!(
                    "<rect x=\"2\" y=\"{:.1}\" width=\"3.2\" height=\"3.2\" rx=\"0.8\" ry=\"0.8\" fill=\"{}\"/><text x=\"6.4\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"2.8\" fill=\"#334155\">{}</text>",
                    legend_y - 2.6,
                    color,
                    legend_y,
                    Self::xml_escape(label)
                ));
                legend_y += 4.5;
            }
            if !blocked.is_empty() {
                svg.push_str(&format!(
                    "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"3.2\" height=\"3.2\" rx=\"0.8\" ry=\"0.8\" fill=\"#cbd5e1\" stroke=\"#64748b\" stroke-width=\"0.35\"/><text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"2.8\" fill=\"#334155\">blocked / reserved</text>",
                    svg_width - 56.0,
                    12.4,
                    svg_width - 51.0,
                    15.0,
                ));
            }
        }
        svg.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"{:.1}\" ry=\"{:.1}\" fill=\"#f8fafc\" stroke=\"#0f172a\" stroke-width=\"0.6\"/>",
            rack_x,
            rack_y,
            spec.overall_width_mm,
            spec.overall_depth_mm,
            spec.corner_radius_mm,
            spec.corner_radius_mm
        ));
        if spec.front_top_clearance_mm > 0.8 {
            svg.push_str(&format!(
                "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#e2e8f0\" stroke=\"#94a3b8\" stroke-width=\"0.3\"/>",
                rack_x + 0.6,
                rack_y + 0.6,
                spec.overall_width_mm - 1.2,
                (spec.front_top_clearance_mm - 1.2).max(0.6),
            ));
        }
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"2.6\" fill=\"#334155\">front lip {:.1} mm | front label face {:.1} mm</text>",
            rack_x + 1.0,
            rack_y + 3.4,
            spec.front_top_clearance_mm,
            spec.front_label_strip_depth_mm
        ));
        for column in 0..spec.columns {
            let (cx, _) = Self::rack_physical_hole_center_mm(spec, 0, column);
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"2.6\" fill=\"#475569\">{}</text>",
                rack_x + cx,
                rack_y + spec.front_top_clearance_mm - 0.8,
                column + 1
            ));
        }
        for row in 0..spec.rows {
            let (_, cy) = Self::rack_physical_hole_center_mm(spec, row, 0);
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" dominant-baseline=\"middle\" font-family=\"monospace\" font-size=\"2.6\" fill=\"#475569\">{}</text>",
                rack_x + spec.edge_margin_mm - 0.6,
                rack_y + cy,
                Self::rack_row_label_from_index(row)
            ));
            for column in 0..spec.columns {
                let coordinate = Self::rack_coordinate_from_row_column(&rack.profile, row, column)?;
                let (cx, cy) = Self::rack_physical_hole_center_mm(spec, row, column);
                let x = rack_x + cx;
                let y = rack_y + cy;
                if blocked.contains(&coordinate) {
                    svg.push_str(&format!(
                        "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"#e2e8f0\" stroke=\"#64748b\" stroke-width=\"0.35\"/><line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#64748b\" stroke-width=\"0.35\"/><line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#64748b\" stroke-width=\"0.35\"/>",
                        x,
                        y,
                        spec.opening_diameter_mm * 0.5,
                        x - 2.2,
                        y - 2.2,
                        x + 2.2,
                        y + 2.2,
                        x - 2.2,
                        y + 2.2,
                        x + 2.2,
                        y - 2.2
                    ));
                    continue;
                }
                svg.push_str(&format!(
                    "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"#ffffff\" stroke=\"#334155\" stroke-width=\"0.35\"/>",
                    x,
                    y,
                    spec.opening_diameter_mm * 0.5
                ));
                if let Some(entry) = placements_by_coordinate.get(&coordinate) {
                    match entry.occupant.as_ref() {
                        Some(RackOccupant::LadderReference { .. }) => {
                            svg.push_str(&format!(
                                "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"#d97706\" fill-opacity=\"0.85\"/>",
                                x,
                                y,
                                spec.opening_diameter_mm * 0.18
                            ));
                        }
                        Some(RackOccupant::Container { .. }) => {
                            let fill = Self::rack_arrangement_color(&entry.arrangement_id);
                            svg.push_str(&format!(
                                "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"{}\" fill-opacity=\"0.28\" stroke=\"{}\" stroke-width=\"0.25\"/>",
                                x,
                                y,
                                spec.opening_diameter_mm * 0.33,
                                fill,
                                fill
                            ));
                        }
                        None => {}
                    }
                }
            }
        }
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"monospace\" font-size=\"2.6\" fill=\"#64748b\">GENtle fabrication SVG</text>",
            svg_width - 1.4,
            svg_height - 1.6
        ));
        svg.push_str("</svg>");
        Ok(svg)
    }

    fn export_rack_hero_svg_string(
        &self,
        rack: &Rack,
        spec: &RackPhysicalTemplateSpec,
    ) -> Result<String, EngineError> {
        let placements = self.sorted_rack_placements(rack)?;
        let mut placements_by_coordinate = HashMap::new();
        for (_, entry) in &placements {
            placements_by_coordinate.insert(entry.coordinate.clone(), entry.clone());
        }
        let blocked = rack
            .profile
            .blocked_coordinates
            .iter()
            .cloned()
            .collect::<HashSet<_>>();

        let margin = 8.0;
        let plate_x = margin;
        let plate_y = margin + 6.0;
        let svg_width = spec.overall_width_mm + margin * 2.0;
        let svg_height = spec.overall_depth_mm + margin * 2.0 + 14.0;
        let label_h = 7.0;
        let label_y = plate_y + spec.overall_depth_mm + 2.0;
        let plate_corner_radius = spec.corner_radius_mm.clamp(1.4, 2.2);
        let orientation_cut = 6.0_f32.min(spec.overall_width_mm * 0.08);
        let is_cell_culture = spec.family == RackPhysicalTemplateFamily::CellCulture;
        let slot_radius = if is_cell_culture {
            (spec.pitch_x_mm.min(spec.pitch_y_mm) * 0.5 - 0.8).max(spec.opening_diameter_mm * 0.5)
        } else {
            (spec.opening_diameter_mm * 0.5).min(spec.pitch_x_mm.min(spec.pitch_y_mm) * 0.45)
        };
        let inner_radius = if is_cell_culture {
            slot_radius * 0.77
        } else {
            slot_radius * 0.62
        };
        let axis_label_font: f32 = if spec.columns > 16 || spec.rows > 12 {
            1.8
        } else if spec.columns > 12 || spec.rows > 8 {
            2.3
        } else {
            3.0
        };
        let coordinate_font: f32 = if spec.columns > 16 || spec.rows > 12 {
            1.3
        } else if spec.columns > 12 || spec.rows > 8 {
            1.8
        } else {
            2.6
        };
        let label_font: f32 = if spec.pitch_x_mm.min(spec.pitch_y_mm) < 8.0 {
            1.25
        } else if spec.pitch_x_mm.min(spec.pitch_y_mm) < 12.0 {
            1.35
        } else {
            2.45
        };
        let rack_title = if rack.name.trim().is_empty() {
            rack.rack_id.trim()
        } else {
            rack.name.trim()
        };
        let rack_title_char_limit =
            ((spec.overall_width_mm - 10.0) / 1.85).floor().max(12.0) as usize;
        let rack_title = Self::truncate_rack_label_text(rack_title, rack_title_char_limit);

        let mut svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.1}mm\" height=\"{:.1}mm\" viewBox=\"0 0 {:.1} {:.1}\" data-rack-hero-template=\"{}\" data-rack-id=\"{}\" data-rack-front-top-clearance-mm=\"{:.1}\">",
            svg_width,
            svg_height,
            svg_width,
            svg_height,
            spec.kind.as_str(),
            Self::xml_escape(&rack.rack_id),
            spec.front_top_clearance_mm
        );
        svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>");
        svg.push_str("<defs>");
        svg.push_str("<filter id=\"hero-soft-shadow\" x=\"-8%\" y=\"-8%\" width=\"116%\" height=\"116%\"><feDropShadow dx=\"0\" dy=\"1.2\" stdDeviation=\"1.8\" flood-color=\"#334155\" flood-opacity=\"0.12\"/></filter>");
        svg.push_str("<linearGradient id=\"hero-plate-fill\" x1=\"0%\" y1=\"0%\" x2=\"100%\" y2=\"100%\"><stop offset=\"0%\" stop-color=\"#ffffff\"/><stop offset=\"100%\" stop-color=\"#eef3f8\"/></linearGradient>");
        svg.push_str("<linearGradient id=\"hero-label-strip\" x1=\"0%\" y1=\"0%\" x2=\"100%\" y2=\"0%\"><stop offset=\"0%\" stop-color=\"#f8fafc\"/><stop offset=\"100%\" stop-color=\"#e8eef5\"/></linearGradient>");
        svg.push_str("<radialGradient id=\"hero-well-floor\" cx=\"50%\" cy=\"48%\" r=\"58%\"><stop offset=\"0%\" stop-color=\"#ffffff\"/><stop offset=\"100%\" stop-color=\"#e2e8f0\"/></radialGradient>");
        svg.push_str("</defs>");
        let plate_outline_path = format!(
            "M {:.2} {:.2} L {:.2} {:.2} Q {:.2} {:.2} {:.2} {:.2} L {:.2} {:.2} Q {:.2} {:.2} {:.2} {:.2} L {:.2} {:.2} Q {:.2} {:.2} {:.2} {:.2} L {:.2} {:.2} Z",
            plate_x + orientation_cut,
            plate_y,
            plate_x + spec.overall_width_mm - plate_corner_radius,
            plate_y,
            plate_x + spec.overall_width_mm,
            plate_y,
            plate_x + spec.overall_width_mm,
            plate_y + plate_corner_radius,
            plate_x + spec.overall_width_mm,
            plate_y + spec.overall_depth_mm - plate_corner_radius,
            plate_x + spec.overall_width_mm,
            plate_y + spec.overall_depth_mm,
            plate_x + spec.overall_width_mm - plate_corner_radius,
            plate_y + spec.overall_depth_mm,
            plate_x + plate_corner_radius,
            plate_y + spec.overall_depth_mm,
            plate_x,
            plate_y + spec.overall_depth_mm,
            plate_x,
            plate_y + spec.overall_depth_mm - plate_corner_radius,
            plate_x,
            plate_y + orientation_cut
        );
        svg.push_str(&format!(
            "<path data-rack-hero-plate-outline=\"1\" data-rack-hero-orientation-cut=\"upper_left\" d=\"{}\" fill=\"url(#hero-plate-fill)\" stroke=\"#64748b\" stroke-width=\"0.70\" filter=\"url(#hero-soft-shadow)\"/>",
            plate_outline_path
        ));
        svg.push_str(&format!(
            "<rect data-rack-hero-label-strip=\"1\" x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" rx=\"1.6\" ry=\"1.6\" fill=\"url(#hero-label-strip)\" stroke=\"#cbd5e1\" stroke-width=\"0.24\"/>",
            plate_x + 3.0,
            label_y,
            spec.overall_width_mm - 6.0,
            label_h
        ));
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"3.1\" font-weight=\"700\" fill=\"#475569\">{}</text>",
            plate_x + 5.0,
            label_y + 4.65,
            Self::xml_escape(&rack_title)
        ));

        for column in 0..spec.columns {
            let (cx, _) = Self::rack_physical_hole_center_mm(spec, 0, column);
            svg.push_str(&format!(
                "<text data-rack-hero-column-label=\"1\" x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"{:.2}\" font-weight=\"700\" fill=\"#64748b\">{}</text>",
                plate_x + cx,
                plate_y - 2.0,
                axis_label_font,
                column + 1
            ));
        }

        for row in 0..spec.rows {
            let (_, cy) = Self::rack_physical_hole_center_mm(spec, row, 0);
            svg.push_str(&format!(
                "<text data-rack-hero-row-label=\"1\" x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" dominant-baseline=\"middle\" font-family=\"monospace\" font-size=\"{:.2}\" font-weight=\"700\" fill=\"#64748b\">{}</text>",
                plate_x - 2.0,
                plate_y + cy,
                axis_label_font,
                Self::rack_row_label_from_index(row)
            ));
            for column in 0..spec.columns {
                let coordinate = Self::rack_coordinate_from_row_column(&rack.profile, row, column)?;
                let (cx_mm, cy_mm) = Self::rack_physical_hole_center_mm(spec, row, column);
                let x = plate_x + cx_mm;
                let y = plate_y + cy_mm;
                let blocked_slot = blocked.contains(&coordinate);
                if is_cell_culture {
                    svg.push_str(&format!(
                        "<circle data-rack-hero-slot=\"1\" data-rack-cell-culture-well=\"1\" data-rack-cell-culture-well-rim=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"#ffffff\" stroke=\"#94a3b8\" stroke-width=\"0.50\"/>",
                        x,
                        y,
                        slot_radius
                    ));
                    svg.push_str(&format!(
                        "<circle data-rack-hero-slot-floor=\"1\" data-rack-cell-culture-well-floor=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"url(#hero-well-floor)\" stroke=\"#cbd5e1\" stroke-width=\"0.28\"/>",
                        x,
                        y,
                        inner_radius
                    ));
                } else {
                    svg.push_str(&format!(
                        "<circle data-rack-hero-slot=\"1\" data-rack-tube-top=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"#f8fafc\" stroke=\"#64748b\" stroke-width=\"0.48\"/>",
                        x,
                        y,
                        slot_radius
                    ));
                    svg.push_str(&format!(
                        "<circle data-rack-hero-slot-floor=\"1\" data-rack-tube-cap=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"url(#hero-well-floor)\" stroke=\"#cbd5e1\" stroke-width=\"0.24\"/>",
                        x,
                        y,
                        inner_radius
                    ));
                }
                if blocked_slot {
                    svg.push_str(&format!(
                        "<line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#94a3b8\" stroke-width=\"0.55\"/><line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#94a3b8\" stroke-width=\"0.55\"/>",
                        x - inner_radius * 0.55,
                        y - inner_radius * 0.55,
                        x + inner_radius * 0.55,
                        y + inner_radius * 0.55,
                        x - inner_radius * 0.55,
                        y + inner_radius * 0.55,
                        x + inner_radius * 0.55,
                        y - inner_radius * 0.55
                    ));
                    continue;
                }
                let has_placement = placements_by_coordinate.contains_key(&coordinate);
                if let Some(entry) = placements_by_coordinate.get(&coordinate) {
                    let arrangement_color = "#0f766e";
                    let cell_culture_ring_attr = if is_cell_culture {
                        " data-rack-cell-culture-arrangement-ring=\"1\""
                    } else {
                        ""
                    };
                    svg.push_str(&format!(
                        "<circle data-rack-hero-arrangement-ring=\"1\"{} data-rack-arrangement-id=\"{}\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"none\" stroke=\"{}\" stroke-width=\"0.62\" stroke-opacity=\"0.78\"/>",
                        cell_culture_ring_attr,
                        Self::xml_escape(&entry.arrangement_id),
                        x,
                        y,
                        (inner_radius + 1.0).min(slot_radius - 0.35),
                        arrangement_color
                    ));
                    let label = if is_cell_culture {
                        self.rack_hero_placement_label(entry)
                    } else if entry.role_label.trim().is_empty() {
                        self.rack_hero_placement_label(entry)
                    } else {
                        entry.role_label.trim().to_string()
                    };
                    let label = if is_cell_culture {
                        label
                    } else {
                        label.replace(['_', '-'], " ")
                    };
                    let label_char_limit = if is_cell_culture { 12 } else { 7 };
                    let lines = Self::wrap_rack_label_text(&label, label_char_limit, 2);
                    let line_count = lines.len().max(1) as f32;
                    let line_gap = (label_font + 0.65).max(1.8);
                    let first_y = y - (line_count - 1.0) * line_gap * 0.5;
                    for (idx, line) in lines.iter().enumerate() {
                        let cell_culture_label_attr = if is_cell_culture {
                            " data-rack-cell-culture-arrangement-label=\"1\""
                        } else {
                            ""
                        };
                        svg.push_str(&format!(
                            "<text data-rack-hero-arrangement-label=\"1\"{} x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" dominant-baseline=\"middle\" font-family=\"monospace\" font-size=\"{:.2}\" font-weight=\"700\" fill=\"{}\">{}</text>",
                            cell_culture_label_attr,
                            x,
                            first_y + idx as f32 * line_gap,
                            label_font,
                            arrangement_color,
                            Self::xml_escape(line)
                        ));
                    }
                }
                if is_cell_culture || !has_placement {
                    let cell_culture_coordinate_attr = if is_cell_culture {
                        " data-rack-cell-culture-coordinate-label=\"1\""
                    } else {
                        ""
                    };
                    svg.push_str(&format!(
                        "<text data-rack-hero-coordinate-label=\"1\"{} x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" dominant-baseline=\"middle\" font-family=\"monospace\" font-size=\"{:.2}\" font-weight=\"700\" fill=\"#475569\" fill-opacity=\"0.82\">{}</text>",
                        cell_culture_coordinate_attr,
                        x,
                        y + inner_radius * 0.76,
                        coordinate_font,
                        Self::xml_escape(&coordinate)
                    ));
                }
            }
        }

        svg.push_str("</svg>");
        Ok(svg)
    }

    fn export_rack_isometric_svg_string(
        &self,
        rack: &Rack,
        spec: &RackPhysicalTemplateSpec,
    ) -> Result<String, EngineError> {
        let placements = self.sorted_rack_placements(rack)?;
        let mut placements_by_coordinate = HashMap::new();
        for (_, entry) in &placements {
            placements_by_coordinate.insert(entry.coordinate.clone(), entry.clone());
        }
        let blocked = rack
            .profile
            .blocked_coordinates
            .iter()
            .cloned()
            .collect::<HashSet<_>>();
        let has_ladder_reference = placements.iter().any(|(_, entry)| {
            matches!(
                entry.occupant.as_ref(),
                Some(RackOccupant::LadderReference { .. })
            )
        });
        let mut arrangement_legend = Vec::new();
        let mut seen_arrangements = HashSet::new();
        for (_, entry) in &placements {
            if seen_arrangements.insert(entry.arrangement_id.clone()) {
                let label = self
                    .state
                    .container_state
                    .arrangements
                    .get(&entry.arrangement_id)
                    .and_then(|arrangement| arrangement.name.clone())
                    .filter(|name| !name.trim().is_empty())
                    .unwrap_or_else(|| entry.arrangement_id.clone());
                arrangement_legend.push((
                    entry.arrangement_id.clone(),
                    label,
                    Self::rack_arrangement_color(&entry.arrangement_id).to_string(),
                ));
            }
        }

        let (top_fill, front_fill, side_fill, strip_fill, strip_text_fill, edge_stroke) =
            match spec.family {
                RackPhysicalTemplateFamily::Storage | RackPhysicalTemplateFamily::StorageBox => (
                    "#f8fafc", "#e2e8f0", "#cbd5e1", "#dbeafe", "#173042", "#475569",
                ),
                RackPhysicalTemplateFamily::Pipetting => (
                    "#e7f6f2", "#b8dfd5", "#8ecaba", "#0f766e", "#f8fafc", "#115e59",
                ),
                RackPhysicalTemplateFamily::CellCulture => (
                    "#fff7ed", "#fed7aa", "#fdba74", "#ea580c", "#fff7ed", "#9a3412",
                ),
                RackPhysicalTemplateFamily::TubeRack => (
                    "#f0fdfa", "#ccfbf1", "#99f6e4", "#115e59", "#f0fdfa", "#134e4a",
                ),
            };
        let skew_x = 0.48;
        let skew_y = 0.32;
        let height_scale = 0.78;
        let margin = 8.0;
        let top_left_x = margin;
        let top_left_y = margin + spec.overall_depth_mm * skew_y;
        let top_front_left = (top_left_x, top_left_y);
        let top_front_right = (top_left_x + spec.overall_width_mm, top_left_y);
        let top_back_left = (
            top_left_x + spec.overall_depth_mm * skew_x,
            top_left_y - spec.overall_depth_mm * skew_y,
        );
        let top_back_right = (top_back_left.0 + spec.overall_width_mm, top_back_left.1);
        let front_bottom_left = (
            top_front_left.0,
            top_front_left.1 + spec.rack_height_mm * height_scale,
        );
        let front_bottom_right = (
            top_front_right.0,
            top_front_right.1 + spec.rack_height_mm * height_scale,
        );
        let back_bottom_right = (
            top_back_right.0,
            top_back_right.1 + spec.rack_height_mm * height_scale,
        );
        let legend_width = if arrangement_legend.is_empty() {
            0.0
        } else {
            70.0
        };
        let svg_width = top_back_right.0 + margin + legend_width;
        let svg_height = front_bottom_left.1 + margin + 16.0;
        let occupied_count = placements.len();
        let total_slots =
            Self::rack_available_coordinates_in_fill_order(&rack.profile)?.len() + blocked.len();
        let rack_title = rack.rack_id.trim().to_string();
        let scope_label = if arrangement_legend.len() == 1 {
            "1 arrangement".to_string()
        } else {
            format!("{} arrangements", arrangement_legend.len())
        };

        let mut svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.1}mm\" height=\"{:.1}mm\" viewBox=\"0 0 {:.1} {:.1}\" data-rack-isometric-template=\"{}\" data-rack-id=\"{}\" data-rack-front-top-clearance-mm=\"{:.1}\">",
            svg_width,
            svg_height,
            svg_width,
            svg_height,
            spec.kind.as_str(),
            Self::xml_escape(&rack.rack_id),
            spec.front_top_clearance_mm
        );
        svg.push_str("<rect x=\"0\" y=\"0\" width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>");
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"4.0\" font-weight=\"700\" fill=\"#173042\">GENtle rack isometric sketch</text>",
            margin,
            4.8
        ));

        svg.push_str(&format!(
            "<polygon points=\"{:.2},{:.2} {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"0.6\"/>",
            top_front_left.0,
            top_front_left.1,
            top_front_right.0,
            top_front_right.1,
            top_back_right.0,
            top_back_right.1,
            top_back_left.0,
            top_back_left.1,
            top_fill,
            edge_stroke
        ));
        svg.push_str(&format!(
            "<polygon points=\"{:.2},{:.2} {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"0.6\"/>",
            top_front_left.0,
            top_front_left.1,
            top_front_right.0,
            top_front_right.1,
            front_bottom_right.0,
            front_bottom_right.1,
            front_bottom_left.0,
            front_bottom_left.1,
            front_fill,
            edge_stroke
        ));
        svg.push_str(&format!(
            "<polygon points=\"{:.2},{:.2} {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"0.6\"/>",
            top_front_right.0,
            top_front_right.1,
            top_back_right.0,
            top_back_right.1,
            back_bottom_right.0,
            back_bottom_right.1,
            front_bottom_right.0,
            front_bottom_right.1,
            side_fill,
            edge_stroke
        ));

        let strip_margin = 1.4;
        let strip_x = top_front_left.0 + strip_margin;
        let strip_y = top_front_left.1 + 1.2;
        let strip_w = (spec.overall_width_mm - strip_margin * 2.0).max(16.0);
        let strip_h = (spec.front_label_strip_depth_mm * 0.82).max(7.2);
        svg.push_str(&format!(
            "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" rx=\"1.2\" ry=\"1.2\" fill=\"{}\" fill-opacity=\"0.94\" stroke=\"{}\" stroke-width=\"0.35\"/>",
            strip_x,
            strip_y,
            strip_w,
            strip_h,
            strip_fill,
            edge_stroke
        ));
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"2.75\" font-weight=\"700\" fill=\"{}\">{}</text>",
            strip_x + 1.4,
            strip_y + 3.0,
            strip_text_fill,
            Self::xml_escape(&rack_title)
        ));
        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"2.15\" fill=\"{}\">{} | {} / {} occupied</text>",
            strip_x + 1.4,
            strip_y + 5.9,
            strip_text_fill,
            Self::xml_escape(&scope_label),
            occupied_count,
            total_slots
        ));

        for column in 0..spec.columns {
            let (cx, _) = Self::rack_physical_hole_center_mm(spec, 0, column);
            let x = top_left_x + cx;
            let y = top_left_y + 1.4;
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"2.4\" fill=\"#475569\">{}</text>",
                x,
                y,
                column + 1
            ));
        }
        for row in 0..spec.rows {
            let (_, cy) = Self::rack_physical_hole_center_mm(spec, row, 0);
            let x = top_left_x + cy * skew_x - 2.0;
            let y = top_left_y - cy * skew_y + 0.8;
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"monospace\" font-size=\"2.4\" fill=\"#475569\">{}</text>",
                x,
                y,
                Self::rack_row_label_from_index(row)
            ));
        }

        let hole_rx = spec.opening_diameter_mm * 0.42;
        let hole_ry = spec.opening_diameter_mm * 0.24;
        let cap_height = match spec.family {
            RackPhysicalTemplateFamily::Storage | RackPhysicalTemplateFamily::StorageBox => 3.0,
            RackPhysicalTemplateFamily::Pipetting => 4.0,
            RackPhysicalTemplateFamily::CellCulture => 1.6,
            RackPhysicalTemplateFamily::TubeRack => 3.0,
        };
        for row in 0..spec.rows {
            for column in 0..spec.columns {
                let coordinate = Self::rack_coordinate_from_row_column(&rack.profile, row, column)?;
                let (cx_mm, cy_mm) = Self::rack_physical_hole_center_mm(spec, row, column);
                let x = top_left_x + cx_mm + cy_mm * skew_x;
                let y = top_left_y - cy_mm * skew_y;
                if blocked.contains(&coordinate) {
                    svg.push_str(&format!(
                        "<ellipse cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"#e2e8f0\" stroke=\"#64748b\" stroke-width=\"0.35\"/><line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#64748b\" stroke-width=\"0.35\"/><line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#64748b\" stroke-width=\"0.35\"/>",
                        x,
                        y,
                        hole_rx,
                        hole_ry,
                        x - hole_rx * 0.75,
                        y - hole_ry * 0.75,
                        x + hole_rx * 0.75,
                        y + hole_ry * 0.75,
                        x - hole_rx * 0.75,
                        y + hole_ry * 0.75,
                        x + hole_rx * 0.75,
                        y - hole_ry * 0.75
                    ));
                    continue;
                }
                if spec.family == RackPhysicalTemplateFamily::CellCulture {
                    svg.push_str(&format!(
                        "<ellipse data-rack-cell-culture-opening=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"#eef2f7\" stroke=\"#94a3b8\" stroke-width=\"0.36\"/>",
                        x,
                        y,
                        hole_rx,
                        hole_ry
                    ));
                    svg.push_str(&format!(
                        "<ellipse data-rack-cell-culture-recess=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"#ffffff\" fill-opacity=\"0.82\" stroke=\"#cbd5e1\" stroke-width=\"0.24\"/>",
                        x,
                        y + hole_ry * 0.08,
                        hole_rx * 0.82,
                        hole_ry * 0.68
                    ));
                } else {
                    svg.push_str(&format!(
                        "<ellipse cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"#ffffff\" stroke=\"#475569\" stroke-width=\"0.35\"/>",
                        x,
                        y,
                        hole_rx,
                        hole_ry
                    ));
                }
                if let Some(entry) = placements_by_coordinate.get(&coordinate) {
                    let (fill, top_fill, stroke) = match entry.occupant.as_ref() {
                        Some(RackOccupant::LadderReference { .. }) => {
                            ("#b45309", "#f59e0b", "#92400e")
                        }
                        Some(RackOccupant::Container { .. }) => {
                            let color = Self::rack_arrangement_color(&entry.arrangement_id);
                            (color, color, "#173042")
                        }
                        None => continue,
                    };
                    if spec.family == RackPhysicalTemplateFamily::CellCulture {
                        let liquid_rx = hole_rx * 0.62;
                        let liquid_ry = hole_ry * 0.46;
                        svg.push_str(&format!(
                            "<ellipse data-rack-cell-culture-well=\"1\" data-rack-cell-culture-medium=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"#f4b6c2\" fill-opacity=\"0.54\" stroke=\"{}\" stroke-opacity=\"0.36\" stroke-width=\"0.24\"/>",
                            x,
                            y + hole_ry * 0.08,
                            liquid_rx,
                            liquid_ry,
                            stroke
                        ));
                        svg.push_str(&format!(
                            "<circle data-rack-cell-culture-arrangement-marker=\"1\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"{}\" fill-opacity=\"0.78\"/>",
                            x + liquid_rx * 0.44,
                            y - liquid_ry * 0.16,
                            liquid_ry * 0.18,
                            top_fill
                        ));
                        svg.push_str(&format!(
                            "<path d=\"M {:.2} {:.2} C {:.2} {:.2}, {:.2} {:.2}, {:.2} {:.2}\" fill=\"none\" stroke=\"#ffffff\" stroke-opacity=\"0.42\" stroke-width=\"0.34\" stroke-linecap=\"round\"/>",
                            x - liquid_rx * 0.58,
                            y - liquid_ry * 0.08,
                            x - liquid_rx * 0.18,
                            y - liquid_ry * 0.54,
                            x + liquid_rx * 0.18,
                            y - liquid_ry * 0.54,
                            x + liquid_rx * 0.56,
                            y - liquid_ry * 0.10
                        ));
                        continue;
                    }
                    let cap_rx = hole_rx * 0.84;
                    let cap_ry = hole_ry * 0.92;
                    let cap_top_y = y - cap_height;
                    let shell_left_x = x - cap_rx;
                    let shell_right_x = x + cap_rx;
                    let shell_interface_y = y - cap_ry * 0.06;
                    let shell_curve_y = y + cap_ry * 0.88;
                    svg.push_str(&format!(
                        "<ellipse cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"#0f172a\" fill-opacity=\"0.12\"/>",
                        x,
                        y + 0.4,
                        cap_rx,
                        cap_ry
                    ));
                    svg.push_str(&format!(
                        "<path data-rack-tube-shell=\"1\" d=\"M {:.2} {:.2} L {:.2} {:.2} Q {:.2} {:.2} {:.2} {:.2} L {:.2} {:.2} Z\" fill=\"{}\" fill-opacity=\"0.92\"/>",
                        shell_left_x,
                        cap_top_y,
                        shell_left_x,
                        shell_interface_y,
                        x,
                        shell_curve_y,
                        shell_right_x,
                        shell_interface_y,
                        shell_right_x,
                        cap_top_y,
                        fill
                    ));
                    svg.push_str(&format!(
                        "<path data-rack-tube-interface=\"1\" d=\"M {:.2} {:.2} Q {:.2} {:.2} {:.2} {:.2}\" fill=\"none\" stroke=\"{}\" stroke-opacity=\"0.35\" stroke-width=\"0.28\" stroke-linecap=\"round\"/>",
                        shell_left_x,
                        shell_interface_y,
                        x,
                        shell_curve_y,
                        shell_right_x,
                        shell_interface_y,
                        stroke
                    ));
                    svg.push_str(&format!(
                        "<ellipse cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"0.25\"/>",
                        x,
                        cap_top_y,
                        cap_rx,
                        cap_ry,
                        top_fill,
                        stroke
                    ));
                    svg.push_str(&format!(
                        "<path d=\"M {:.2} {:.2} C {:.2} {:.2}, {:.2} {:.2}, {:.2} {:.2}\" fill=\"none\" stroke=\"#ffffff\" stroke-opacity=\"0.35\" stroke-width=\"0.25\"/>",
                        x - cap_rx * 0.55,
                        cap_top_y + 0.05,
                        x - cap_rx * 0.2,
                        cap_top_y - cap_ry * 0.7,
                        x + cap_rx * 0.15,
                        cap_top_y - cap_ry * 0.7,
                        x + cap_rx * 0.4,
                        cap_top_y + 0.05
                    ));
                }
            }
        }

        if !arrangement_legend.is_empty() {
            let legend_x = top_back_right.0 + 8.0;
            let mut legend_y = top_back_left.1 + 8.0;
            svg.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"3.0\" font-weight=\"700\" fill=\"#173042\">Occupancy</text>",
                legend_x,
                legend_y
            ));
            legend_y += 4.0;
            for (_, label, color) in &arrangement_legend {
                svg.push_str(&format!(
                    "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"4.0\" height=\"4.0\" rx=\"1.0\" ry=\"1.0\" fill=\"{}\"/><text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"2.5\" fill=\"#334155\">{}</text>",
                    legend_x,
                    legend_y - 3.0,
                    color,
                    legend_x + 6.0,
                    legend_y,
                    Self::xml_escape(&Self::rack_compact_display_label(label, 26))
                ));
                legend_y += 5.0;
            }
            if has_ladder_reference {
                svg.push_str(&format!(
                    "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"4.0\" height=\"4.0\" rx=\"1.0\" ry=\"1.0\" fill=\"#f59e0b\"/><text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"2.5\" fill=\"#334155\">ladder reference</text>",
                    legend_x,
                    legend_y - 3.0,
                    legend_x + 6.0,
                    legend_y
                ));
                legend_y += 5.0;
            }
            if !blocked.is_empty() {
                svg.push_str(&format!(
                    "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"4.0\" height=\"4.0\" rx=\"1.0\" ry=\"1.0\" fill=\"#e2e8f0\" stroke=\"#64748b\" stroke-width=\"0.25\"/><text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"2.5\" fill=\"#334155\">blocked / reserved</text>",
                    legend_x,
                    legend_y - 3.0,
                    legend_x + 6.0,
                    legend_y
                ));
            }
        }

        svg.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"monospace\" font-size=\"2.4\" fill=\"#64748b\">template={} | family={} | positions={}</text>",
            margin,
            svg_height - 4.0,
            spec.kind.as_str(),
            spec.family.as_str(),
            occupied_count
        ));
        svg.push_str("</svg>");
        Ok(svg)
    }

    pub(super) fn export_rack_fabrication_svg(
        &self,
        rack_id: &str,
        template: RackPhysicalTemplateKind,
        path: &str,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let spec = Self::rack_physical_template_spec(
            template,
            &rack.profile,
            rack.carrier_pitch_override_um,
        )?;
        let mut svg = self.export_rack_physical_svg_string(rack, &spec)?;
        if spec.support_mode.is_some() {
            let mut disclosure = String::new();
            Self::append_carrier_disclosures_svg(&mut disclosure, &spec);
            svg = svg.replacen("</svg>", &format!("{disclosure}</svg>"), 1);
        }
        fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write rack fabrication SVG '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(spec)
    }

    pub(super) fn export_rack_isometric_svg(
        &self,
        rack_id: &str,
        template: RackPhysicalTemplateKind,
        path: &str,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let spec = Self::rack_physical_template_spec(
            template,
            &rack.profile,
            rack.carrier_pitch_override_um,
        )?;
        let mut svg = self.export_rack_isometric_svg_string(rack, &spec)?;
        if spec.support_mode.is_some() {
            let mut disclosure = String::new();
            Self::append_carrier_disclosures_svg(&mut disclosure, &spec);
            svg = svg.replacen("</svg>", &format!("{disclosure}</svg>"), 1);
        }
        fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write rack isometric SVG '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(spec)
    }

    pub(super) fn export_rack_hero_svg(
        &self,
        rack_id: &str,
        template: RackPhysicalTemplateKind,
        path: &str,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let spec = Self::rack_physical_template_spec(
            template,
            &rack.profile,
            rack.carrier_pitch_override_um,
        )?;
        let mut svg = self.export_rack_hero_svg_string(rack, &spec)?;
        if spec.support_mode.is_some() {
            let mut disclosure = String::new();
            Self::append_carrier_disclosures_svg(&mut disclosure, &spec);
            svg = svg.replacen("</svg>", &format!("{disclosure}</svg>"), 1);
        }
        fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write rack hero SVG '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(spec)
    }

    pub(super) fn export_rack_openscad(
        &self,
        rack_id: &str,
        template: RackPhysicalTemplateKind,
        path: &str,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let spec = Self::rack_physical_template_spec(
            template,
            &rack.profile,
            rack.carrier_pitch_override_um,
        )?;
        if spec.family == RackPhysicalTemplateFamily::StorageBox {
            let geometry = spec
                .storage_box
                .as_ref()
                .ok_or_else(|| EngineError::invalid_input("box_geometry_unavailable"))?;
            let mut scad = format!(
                "// GENtle-derived storage box\n// rack_id={}\n// template={}\n// support_mode=floor_seated\n// geometry_basis=drawing_derived_unverified_storage_box\n",
                serde_json::to_string(rack_id)
                    .map_err(|e| EngineError::invalid_input(e.to_string()))?,
                spec.kind.as_str()
            );
            for text in &spec.nonclaims {
                scad.push_str(&format!("// nonclaim: {text}\n"));
            }
            for text in &spec.assumptions {
                scad.push_str(&format!("// assumption: {text}\n"));
            }
            let fields = serde_json::to_value(geometry)
                .map_err(|e| EngineError::invalid_input(e.to_string()))?;
            for (name, value) in fields
                .as_object()
                .ok_or_else(|| EngineError::invalid_input("box_geometry_invalid"))?
            {
                scad.push_str(&format!("{name} = {value};\n"));
            }
            scad.push_str(STORAGE_BOX_SCAD);
            fs::write(path, scad).map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not write storage box OpenSCAD '{path}': {e}"),
                cause_chain: vec![],
            })?;
            return Ok(spec);
        }
        let blocked = rack
            .profile
            .blocked_coordinates
            .iter()
            .cloned()
            .collect::<HashSet<_>>();
        let safe_lock = matches!(
            template,
            RackPhysicalTemplateKind::SafeLockTubeRackCollarSeated
                | RackPhysicalTemplateKind::SafeLockTubeRackFloorSeated
        );
        let mut scad = format!(
            "// GENtle rack OpenSCAD export\n// rack_id={}\n// template={}\n// family={}\n// format={}\n$fn = 56;\n\nouter_width = {:.3};\nouter_depth = {:.3};\nrack_height = {:.3};\nopening_diameter = {:.3};\nfloor_thickness = {:.3};\nfront_top_clearance = {:.3};\nfront_label_strip_depth = {:.3};\nfront_label_strip_recess = {:.3};\ncorner_radius = {:.3};\n\nmodule gentle_rack() {{\n    difference() {{\n",
            rack.rack_id,
            spec.kind.as_str(),
            spec.family.as_str(),
            spec.container_format,
            spec.overall_width_mm,
            spec.overall_depth_mm,
            spec.rack_height_mm,
            spec.opening_diameter_mm,
            spec.floor_thickness_mm,
            spec.front_top_clearance_mm,
            spec.front_label_strip_depth_mm,
            spec.front_label_strip_recess_mm,
            spec.corner_radius_mm
        );
        scad.push_str(if safe_lock {
            SAFE_LOCK_RACK_BODY_SCAD
        } else {
            "        cube([outer_width, outer_depth, rack_height], false);\n"
        });
        if let Some(mode) = spec.support_mode {
            let mut header = format!(
                "// support_mode={}\n// geometry_basis={}\n",
                mode.as_str(),
                spec.geometry_basis.as_deref().unwrap_or("unavailable")
            );
            for text in &spec.nonclaims {
                header.push_str(&format!("// nonclaim: {text}\n"));
            }
            for text in &spec.assumptions {
                header.push_str(&format!("// assumption: {text}\n"));
            }
            scad.insert_str(0, &header);
        }
        for row in 0..spec.rows {
            for column in 0..spec.columns {
                let coordinate = Self::rack_coordinate_from_row_column(&rack.profile, row, column)?;
                if blocked.contains(&coordinate) {
                    continue;
                }
                let (cx, cy) = Self::rack_physical_hole_center_mm(&spec, row, column);
                scad.push_str(&format!(
                    "        translate([{:.3}, {:.3}, floor_thickness]) cylinder(h=rack_height - floor_thickness + 0.10, d=opening_diameter);\n",
                    cx, cy
                ));
            }
        }
        let label_strip_depth = if safe_lock {
            "front_label_strip_depth".to_string()
        } else {
            format!("{:.3}", (spec.front_top_clearance_mm - 1.6).max(0.0))
        };
        scad.push_str(&format!(
            "        translate([{:.3}, {:.3}, rack_height - front_label_strip_recess]) cube([{:.3}, {}, front_label_strip_recess + 0.05], false);\n",
            spec.outer_wall_mm * 0.5,
            0.8,
            (spec.overall_width_mm - spec.outer_wall_mm).max(0.0),
            label_strip_depth
        ));
        scad.push_str("    }\n}\n\ngentle_rack();\n");
        fs::write(path, scad).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write rack OpenSCAD '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(spec)
    }

    pub(super) fn export_rack_simulation_json(
        &self,
        rack_id: &str,
        template: RackPhysicalTemplateKind,
        path: &str,
    ) -> Result<RackPhysicalTemplateSpec, EngineError> {
        let rack = self
            .state
            .container_state
            .racks
            .get(rack_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Rack '{rack_id}' not found"),

                cause_chain: vec![],
            })?;
        let spec = Self::rack_physical_template_spec(
            template,
            &rack.profile,
            rack.carrier_pitch_override_um,
        )?;
        let placements = self.sorted_rack_placements(rack)?;
        let blocked = rack
            .profile
            .blocked_coordinates
            .iter()
            .cloned()
            .collect::<HashSet<_>>();
        let mut placements_by_coordinate = HashMap::new();
        for (_, entry) in &placements {
            placements_by_coordinate.insert(entry.coordinate.clone(), entry.clone());
        }

        let mut arrangement_ids = Vec::new();
        let mut seen_arrangements = HashSet::new();
        for (_, entry) in &placements {
            if seen_arrangements.insert(entry.arrangement_id.clone()) {
                arrangement_ids.push(entry.arrangement_id.clone());
            }
        }
        let arrangement_blocks = arrangement_ids
            .into_iter()
            .filter_map(|arrangement_id| {
                let entries = placements
                    .iter()
                    .filter(|(_, entry)| entry.arrangement_id == arrangement_id)
                    .map(|(_, entry)| entry)
                    .collect::<Vec<_>>();
                let first = entries.first()?;
                let last = entries.last()?;
                let arrangement = self.state.container_state.arrangements.get(&arrangement_id);
                let role_labels = entries
                    .iter()
                    .map(|entry| entry.role_label.clone())
                    .collect::<Vec<_>>();
                Some(serde_json::json!({
                    "arrangement_id": arrangement_id,
                    "arrangement_name": arrangement
                        .and_then(|arrangement| arrangement.name.clone())
                        .filter(|name| !name.trim().is_empty())
                        .unwrap_or_else(|| first.arrangement_id.clone()),
                    "coordinate_start": first.coordinate,
                    "coordinate_end": last.coordinate,
                    "placement_count": entries.len(),
                    "role_labels": role_labels,
                    "created_by_op": arrangement.and_then(|arrangement| arrangement.created_by_op.clone()),
                }))
            })
            .collect::<Vec<_>>();

        let mut slots = Vec::with_capacity(spec.rows.saturating_mul(spec.columns));
        for row in 0..spec.rows {
            for column in 0..spec.columns {
                let coordinate = Self::rack_coordinate_from_row_column(&rack.profile, row, column)?;
                let (center_x_mm, center_y_mm) =
                    Self::rack_physical_hole_center_mm(&spec, row, column);
                let entry = placements_by_coordinate.get(&coordinate);
                let occupant = match entry.and_then(|entry| entry.occupant.as_ref()) {
                    Some(RackOccupant::Container { container_id }) => {
                        let container = self.state.container_state.containers.get(container_id);
                        let sequence_id = container
                            .and_then(|container| container.members.first())
                            .cloned();
                        let sequence = sequence_id
                            .as_ref()
                            .and_then(|seq_id| self.state.sequences.get(seq_id));
                        serde_json::json!({
                            "kind": "container",
                            "container_id": container_id,
                            "container_name": container.and_then(|container| container.name.clone()),
                            "sequence_id": sequence_id,
                            "length_bp": sequence.map(|dna| dna.len()),
                            "topology": sequence.map(|dna| if dna.is_circular() { "circular" } else { "linear" }),
                            "created_by_op": container.and_then(|container| container.created_by_op.clone()),
                        })
                    }
                    Some(RackOccupant::LadderReference { ladder_name }) => {
                        serde_json::json!({
                            "kind": "ladder_reference",
                            "ladder_name": ladder_name,
                        })
                    }
                    None => serde_json::Value::Null,
                };
                slots.push(serde_json::json!({
                    "coordinate": coordinate,
                    "row": row,
                    "column": column,
                    "fill_ordinal": Self::rack_fill_ordinal(&rack.profile, row, column),
                    "blocked": blocked.contains(&coordinate),
                    "center_mm": {
                        "x": center_x_mm,
                        "y": center_y_mm,
                    },
                    "arrangement_id": entry.map(|entry| entry.arrangement_id.clone()),
                    "arrangement_name": entry.map(|entry| self.rack_arrangement_display_name(&entry.arrangement_id)),
                    "order_index": entry.map(|entry| entry.order_index),
                    "role_label": entry.map(|entry| entry.role_label.clone()),
                    "occupant": occupant,
                }));
            }
        }

        let payload = serde_json::json!({
            "schema": "gentle.rack_simulation_export.v1",
            "rack": {
                "rack_id": &rack.rack_id,
                "name": &rack.name,
                "created_by_op": &rack.created_by_op,
                "created_at_unix_ms": rack.created_at_unix_ms,
                "profile": &rack.profile,
            },
            "physical_template": &spec,
            "arrangement_blocks": arrangement_blocks,
            "slots": slots,
        });
        let payload_text = serde_json::to_string_pretty(&payload).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not serialize rack simulation JSON '{}': {e}", path),

            cause_chain: vec![],
        })?;
        fs::write(path, payload_text).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write rack simulation JSON '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(spec)
    }

    pub(super) fn set_arrangement_ladders(
        &mut self,
        arrangement_id: &str,
        ladders: Option<Vec<String>>,
    ) -> Result<Vec<String>, EngineError> {
        let arrangement_id = arrangement_id.trim();
        if arrangement_id.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "arrangement_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let arrangement = self
            .state
            .container_state
            .arrangements
            .get_mut(arrangement_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Arrangement '{arrangement_id}' not found"),

                cause_chain: vec![],
            })?;
        if arrangement.mode != ArrangementMode::Serial {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Arrangement '{}' is mode '{:?}', only serial arrangements can update gel ladders",
                    arrangement_id, arrangement.mode
                ),

                cause_chain: vec![],
            });
        }
        let normalized = Self::normalize_serial_gel_ladders_owned(ladders);
        arrangement.ladders = normalized.clone();
        Ok(normalized)
    }

    pub(super) fn set_container_declared_contents_exclusive(
        &mut self,
        container_id: &str,
        exclusive: bool,
    ) -> Result<bool, EngineError> {
        let container_id = container_id.trim();
        if container_id.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "container_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let container = self
            .state
            .container_state
            .containers
            .get_mut(container_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Container '{container_id}' not found"),

                cause_chain: vec![],
            })?;
        let changed = container.declared_contents_exclusive != exclusive;
        container.declared_contents_exclusive = exclusive;
        Ok(changed)
    }

    pub(super) fn add_container(
        &mut self,
        members: &[SeqId],
        kind: ContainerKind,
        name: Option<String>,
        created_by_op: Option<&str>,
    ) -> Option<ContainerId> {
        if members.is_empty() {
            return None;
        }
        let container_id = self.next_container_id();
        let container = Container {
            container_id: container_id.clone(),
            kind,
            name,
            members: members.to_vec(),
            declared_contents_exclusive: true,
            created_by_op: created_by_op.map(ToString::to_string),
            created_at_unix_ms: Self::now_unix_ms(),
        };
        self.state
            .container_state
            .containers
            .insert(container_id.clone(), container);
        for seq_id in members {
            self.state
                .container_state
                .seq_to_latest_container
                .insert(seq_id.clone(), container_id.clone());
        }
        Some(container_id)
    }

    pub(super) fn exact_singleton_container_for_seq(&self, seq_id: &str) -> Option<ContainerId> {
        if let Some(container_id) = self
            .state
            .container_state
            .seq_to_latest_container
            .get(seq_id)
            .filter(|container_id| {
                self.state
                    .container_state
                    .containers
                    .get(*container_id)
                    .is_some_and(|container| {
                        matches!(container.kind, ContainerKind::Singleton)
                            && container.members == vec![seq_id.to_string()]
                    })
            })
        {
            return Some(container_id.clone());
        }

        let mut exact_matches = self
            .state
            .container_state
            .containers
            .values()
            .filter(|container| {
                matches!(container.kind, ContainerKind::Singleton)
                    && container.members == vec![seq_id.to_string()]
            })
            .map(|container| container.container_id.clone())
            .collect::<Vec<_>>();
        exact_matches.sort();
        exact_matches.into_iter().next()
    }

    pub(super) fn ensure_exact_singleton_container_for_seq(
        &mut self,
        seq_id: &str,
        created_by_op: Option<&str>,
    ) -> Result<ContainerId, EngineError> {
        if let Some(container_id) = self.exact_singleton_container_for_seq(seq_id) {
            return Ok(container_id);
        }
        if !self.state.sequences.contains_key(seq_id) {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found for singleton container creation"),

                cause_chain: vec![],
            });
        }
        let name = self
            .state
            .sequences
            .get(seq_id)
            .and_then(|dna| dna.name().clone())
            .filter(|name| !name.trim().is_empty())
            .unwrap_or_else(|| seq_id.to_string());
        self.add_container(
            &[seq_id.to_string()],
            ContainerKind::Singleton,
            Some(name),
            created_by_op,
        )
        .ok_or_else(|| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not create singleton container for sequence '{seq_id}'"),

            cause_chain: vec![],
        })
    }

    pub(super) fn reconcile_containers(&mut self) {
        let mut seq_ids: Vec<SeqId> = self.state.sequences.keys().cloned().collect();
        // Fallback IDs must not depend on randomized HashMap iteration.
        seq_ids.sort_unstable();
        for seq_id in &seq_ids {
            if !self
                .state
                .container_state
                .seq_to_latest_container
                .contains_key(seq_id)
            {
                let _ = self.add_container(
                    std::slice::from_ref(seq_id),
                    ContainerKind::Singleton,
                    Some(format!("Imported sequence {seq_id}")),
                    None,
                );
            }
        }
    }

    pub(super) fn add_container_from_result(&mut self, op: &Operation, result: &OpResult) {
        if result.created_seq_ids.is_empty() {
            return;
        }
        // Primer-pair design operations materialize one explicit container per
        // accepted pair inside the operation handler; skip generic aggregate
        // container creation so seq_to_latest_container keeps pointing to the
        // pair-scoped container.
        if matches!(
            op,
            Operation::DesignPrimerPairs { .. }
                | Operation::DesignInsertionPrimerPairs { .. }
                | Operation::PcrOverlapExtensionMutagenesis { .. }
                | Operation::TestCdnaPcr { .. }
                | Operation::TestCdnaQpcr { .. }
                | Operation::DigestCollection { .. }
                | Operation::CreateGeneSetPool { .. }
        ) {
            return;
        }
        // Gibson apply materializes explicit singleton containers and its
        // arrangement directly inside the operation handler, so the generic
        // fallback must stay out of the way here.
        if matches!(op, Operation::ApplyGibsonAssemblyPlan { .. }) {
            return;
        }
        let kind = if matches!(op, Operation::SelectCandidate { .. }) {
            ContainerKind::Selection
        } else if result.created_seq_ids.len() > 1 {
            ContainerKind::Pool
        } else {
            ContainerKind::Singleton
        };
        let name = match op {
            Operation::LoadFile { .. } | Operation::ImportSequenceFileRecords { .. } => {
                Some("Imported sequence".to_string())
            }
            Operation::CreateSequenceFromText { .. } => Some("Inline sequence".to_string()),
            Operation::ApplyDnaSequenceDesign { .. } => {
                Some("Synthetic sequence design".to_string())
            }
            Operation::ImportUniprotEntrySequence { .. } => {
                Some("Imported UniProt sequence".to_string())
            }
            Operation::Digest { .. } => Some("Digest products".to_string()),
            Operation::DigestContainer { .. } => Some("Digest products".to_string()),
            Operation::MergeContainers { .. } => Some("Merged container".to_string()),
            Operation::MergeContainersById { .. } => Some("Merged container".to_string()),
            Operation::Ligation { .. } => Some("Ligation products".to_string()),
            Operation::LigationContainer { .. } => Some("Ligation products".to_string()),
            Operation::Pcr { .. }
            | Operation::PcrAdvanced { .. }
            | Operation::PcrMutagenesis { .. } => Some("PCR products".to_string()),
            Operation::QuikChangeStylePlasmidMutagenesis { .. } => {
                Some("Mutagenesis design".to_string())
            }
            Operation::ExtractRegion { .. } => Some("Extracted region".to_string()),
            Operation::ExtractAnchoredRegion { .. } => Some("Extracted region".to_string()),
            Operation::DeriveSplicingReferences { .. } => {
                Some("Derived splicing references".to_string())
            }
            Operation::ExtractGenomeRegion { .. } => Some("Extracted genome region".to_string()),
            Operation::ExtractGenomeGene { .. } => Some("Extracted genome gene".to_string()),
            Operation::FetchGenBankAccession { .. } => Some("Fetched GenBank sequence".to_string()),
            Operation::FetchDbSnpRegion { .. } => Some("Fetched dbSNP region".to_string()),
            Operation::FetchUniprotLinkedGenBank { .. } => {
                Some("Fetched UniProt-linked GenBank sequence".to_string())
            }
            Operation::ExtendGenomeAnchor { .. } => Some("Extended genome anchor".to_string()),
            Operation::ImportGenomeBedTrack { .. } => Some("Imported BED track".to_string()),
            Operation::ImportGenomeBigWigTrack { .. } => Some("Imported BigWig track".to_string()),
            Operation::ImportGenomeVcfTrack { .. } => Some("Imported VCF track".to_string()),
            Operation::ImportBlastHitsTrack { .. } => Some("Imported BLAST hit track".to_string()),
            Operation::SelectCandidate { .. } => Some("Selected candidate".to_string()),
            Operation::FilterByMolecularWeight { .. } => {
                Some("Molecular-weight filtered".to_string())
            }
            Operation::FilterByDesignConstraints { .. } => {
                Some("Design constraints filtered".to_string())
            }
            Operation::FilterContainerByMolecularWeight { .. } => {
                Some("Molecular-weight filtered".to_string())
            }
            Operation::DeriveTranscriptSequences { .. } => {
                Some("Derived transcript sequence".to_string())
            }
            Operation::Reverse { .. }
            | Operation::Complement { .. }
            | Operation::ReverseComplement { .. }
            | Operation::Branch { .. } => Some("Derived sequence".to_string()),
            _ => None,
        };
        let _ = self.add_container(&result.created_seq_ids, kind, name, Some(&result.op_id));
    }

    pub(super) fn add_lineage_edges(
        &mut self,
        parent_seq_ids: &[SeqId],
        created_seq_ids: &[SeqId],
        op_id: &str,
        run_id: &str,
    ) {
        if parent_seq_ids.is_empty() || created_seq_ids.is_empty() {
            return;
        }
        let parent_nodes: Vec<NodeId> = parent_seq_ids
            .iter()
            .map(|seq_id| self.ensure_lineage_node(seq_id))
            .collect();
        let child_nodes: Vec<NodeId> = created_seq_ids
            .iter()
            .map(|seq_id| self.ensure_lineage_node(seq_id))
            .collect();
        for from_node_id in &parent_nodes {
            for to_node_id in &child_nodes {
                self.state.lineage.edges.push(LineageEdge {
                    from_node_id: from_node_id.clone(),
                    to_node_id: to_node_id.clone(),
                    op_id: op_id.to_string(),
                    run_id: run_id.to_string(),
                });
            }
        }
    }

    pub(super) fn unique_seq_id(&self, base: &str) -> SeqId {
        if !self.state.sequences.contains_key(base) {
            return base.to_string();
        }
        let mut i = 2usize;
        loop {
            let candidate = format!("{base}_{i}");
            if !self.state.sequences.contains_key(&candidate) {
                return candidate;
            }
            i += 1;
        }
    }

    pub(super) fn prepare_sequence(dna: &mut DNAsequence) {
        Self::prepare_sequence_light(dna);
        dna.update_computed_features();
    }

    pub(super) fn prepare_sequence_light(dna: &mut DNAsequence) {
        *dna.restriction_enzymes_mut() = active_restriction_enzymes();
        dna.set_max_restriction_enzyme_sites(None);
        dna.set_methylation_mode(MethylationMode::both());
    }
}
