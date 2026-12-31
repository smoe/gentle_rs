//! Print one conceptual SVG to stdout. Page numbers start at 1.
use gentle_render::assembly_story::{Strategy, page};
fn main() -> Result<(), String> {
    let usage = "usage: assembly_story gibson|golden-gate INSERT_COUNT [PAGE] or assembly_story golden-gate-closeup";
    let mut args = std::env::args().skip(1);
    let m = match args.next().as_deref() {
        Some("golden-gate-closeup") if args.len() == 0 => {
            println!("{}", gentle_render::assembly_story::golden_gate_closeup());
            return Ok(());
        }
        Some("gibson") => Strategy::Gibson,
        Some("golden-gate") => Strategy::GoldenGate,
        _ => return Err(usage.into()),
    };
    let n = args
        .next()
        .ok_or(usage)?
        .parse::<usize>()
        .map_err(|_| usage)?;
    let p = args
        .next()
        .unwrap_or_else(|| "1".into())
        .parse::<usize>()
        .map_err(|_| usage)?;
    if args.next().is_some() {
        return Err(usage.into());
    }
    println!(
        "{}",
        page(m, n, p.checked_sub(1).ok_or(usage)?).ok_or("invalid count or page")?
    );
    Ok(())
}
