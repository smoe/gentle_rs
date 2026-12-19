//! Bounded local EPDnew file input and the BED8 TSS geometry shared with TATA screening.

use super::{EngineError, ErrorCode};
use std::collections::BTreeSet;
use std::io::Read;

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::new(ErrorCode::InvalidInput, message)
}

pub(super) fn text_file(path: &str) -> Result<Option<String>, EngineError> {
    let file = match std::fs::File::open(path) {
        Ok(file) => file,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(invalid(format!("Cannot read EPD file '{path}': {e}"))),
    };
    let mut bytes = Vec::new();
    file.take(32 * 1024 * 1024 + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| invalid(format!("Cannot read EPD file '{path}': {e}")))?;
    if bytes.len() > 32 * 1024 * 1024 {
        return Err(invalid("EPD input exceeds 32 MiB bound"));
    }
    String::from_utf8(bytes)
        .map(Some)
        .map_err(|e| invalid(format!("EPD input is not UTF-8: {e}")))
}

#[derive(Debug)]
pub(super) struct EpdPromoter {
    pub(super) chromosome: String,
    pub(super) start: usize,
    pub(super) end: usize,
    pub(super) tss: usize,
    pub(super) reverse: bool,
    pub(super) id: String,
}

pub(super) fn parse_epd_bed(bed: &str) -> Result<Vec<EpdPromoter>, EngineError> {
    let mut promoters = Vec::new();
    let mut ids = BTreeSet::new();
    for (line_index, line) in bed.lines().enumerate() {
        let line = line.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let error = || {
            invalid(format!(
                "Invalid EPD BED8 line {}: expected official 60-bp promoter / 11-bp thick TSS segment",
                line_index + 1
            ))
        };
        if fields.len() < 8 {
            return Err(error());
        }
        let number = |i: usize| fields[i].parse::<usize>().map_err(|_| error());
        let (start, end, thick_start, thick_end) = (number(1)?, number(2)?, number(6)?, number(7)?);
        let reverse = match fields[5] {
            "+" => false,
            "-" => true,
            _ => return Err(error()),
        };
        if end.checked_sub(start) != Some(60)
            || thick_end.checked_sub(thick_start) != Some(11)
            || thick_start < start
            || thick_end > end
            || (reverse && thick_start != start)
            || (!reverse && thick_end != end)
        {
            return Err(error());
        }
        if !ids.insert(fields[3].to_string()) {
            return Err(invalid("Duplicate EPD BED promoter ID"));
        }
        promoters.push(EpdPromoter {
            start,
            end,
            chromosome: fields[0].to_string(),
            tss: if reverse { thick_end - 1 } else { thick_start },
            reverse,
            id: fields[3].to_string(),
        });
    }
    if promoters.is_empty() {
        return Err(invalid("EPD BED has no promoter records"));
    }
    Ok(promoters)
}
