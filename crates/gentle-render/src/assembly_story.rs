//! Teaching diagrams: one vector and an ordered set of symbolic inserts.
//! The order is an illustration, never inferred from sequence or chemistry.
use std::f64::consts::PI;
use std::fmt::Write;

/// Two explanations for an identical intended circular map.
#[derive(Clone, Copy, Debug)]
pub enum Strategy {
    Gibson,
    GoldenGate,
}
pub const PER_PAGE: usize = 6;
const BLUE: &str = "#193955";
const COLORS: [&str; 6] = [
    "#bd4354", "#11776c", "#5950aa", "#ad591c", "#236ca2", "#913e83",
];
fn colour(i: usize) -> &'static str {
    COLORS[(i - 1) % 6]
}
fn arc(s: &mut String, a: f64, b: f64, c: &str, id: &str) {
    let (x, y) = (980., 382.);
    let r = 132.;
    let point = |u: f64| (x + r * u.cos(), y + r * u.sin());
    let ((x1, y1), (x2, y2)) = (point(a), point(b));
    write!(s,r#"<path data-part="{id}" d="M{x1:.4} {y1:.4} A132 132 0 {} 1 {x2:.4} {y2:.4}" fill="none" stroke="{c}" stroke-width="36"/>"#,u8::from(b-a>PI)).unwrap();
}
fn label(s: &mut String, x: f64, y: f64, v: &str, c: &str) {
    write!(s,r#"<text x="{x:.2}" y="{y:.2}" text-anchor="middle" fill="{c}" font-weight="bold" font-size="18">{v}</text>"#).unwrap()
}
fn target(s: &mut String, n: usize, start: usize, last: usize) {
    s.push_str(r#"<g id="shared-target">"#);
    let a = -PI * 0.86;
    let b = -PI * 0.14;
    arc(s, b, a + 2. * PI, BLUE, "V");
    let pos = |i: usize| a + (b - a) * i as f64 / n as f64;
    if start > 1 {
        arc(s, a, pos(start - 1), "#c9d3dc", "earlier")
    }
    if last < n {
        arc(s, pos(last), b, "#c9d3dc", "later")
    }
    for i in start..=last {
        let (lo, hi) = (pos(i - 1), pos(i));
        arc(s, lo, hi, colour(i), &i.to_string());
        if n <= 6 {
            let m = (lo + hi) / 2.;
            label(
                s,
                980. + 132. * m.cos(),
                388. + 132. * m.sin(),
                &i.to_string(),
                "white",
            )
        }
    }
    label(s, 980., 520., "V", "white");
    label(s, 980., 368., "ONE TARGET", BLUE);
    label(s, 980., 398., &format!("V + {n}"), BLUE);
    s.push_str("</g>");
}
/// Render one zero-based page. The vector is additional to the insert count.
/// Streaming pages bounds the SVG size even for a large symbolic inventory.
pub fn page(method: Strategy, n: usize, p: usize) -> Option<String> {
    let pages = n.div_ceil(PER_PAGE);
    if p >= pages {
        return None;
    }
    let first = p * PER_PAGE + 1;
    let last = n.min(first.saturating_add(PER_PAGE - 1));
    let (name, tag, concept, summary) = match method {
        Strategy::Gibson => (
            "Gibson assembly",
            "Shared sequence",
            "A common region aligns two pieces.",
            "Like a landmark in two photos, it appears once in the joined view.",
        ),
        Strategy::GoldenGate => (
            "Golden Gate assembly",
            "Matching ends",
            "Complementary ends fit together.",
            "Type IIS enzymes recognise one region and cut outside it. The recognition site can be left out of the product.",
        ),
    };
    let slide = p + 1;
    let mut s = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="800" viewBox="0 0 1200 800" role="img" aria-labelledby="title desc" font-family="DejaVu Sans" fill="#193955" data-inserts="{n}" data-page="{slide}">
<title id="title">{name}: vector and {n} insert(s)</title><desc id="desc">{concept} {summary} Intended arrangement only. Page {slide} of {pages}.</desc>
<rect width="1200" height="800" fill="#f3f5f2"/>
<g font-weight="bold"><text x="44" y="46" font-size="18" fill="#11776c">GENtle    /    ASSEMBLY STORIES</text><text x="1154" y="46" font-size="18" text-anchor="end">{slide} / {pages}</text>
<text x="42" y="108" font-size="49">{name}</text></g>
<text x="45" y="144" font-size="21">Same intended ring, different explanation. What tells us how the pieces came together?</text>
<rect x="38" y="173" width="310" height="415" rx="18" fill="white"/><rect x="365" y="173" width="410" height="415" rx="18" fill="white"/><rect x="792" y="173" width="370" height="415" rx="18" fill="white"/>
<g font-size="21" font-weight="bold"><text x="60" y="213">1   Starting pieces</text><text x="387" y="213">2   {tag}</text><text x="814" y="213">3   Intended ring</text></g>
<circle cx="193" cy="301" r="52" fill="none" stroke="#193955" stroke-width="17"/><path d="M153 268 A52 52 0 0 1 233 268" stroke="#c9d3dc" stroke-width="18" fill="none"/>
<text x="193" y="308" text-anchor="middle" font-weight="bold" font-size="17">V</text>
<text x="193" y="391" text-anchor="middle" font-size="17">Vector · grey part replaced</text>"##
    );
    for i in first..=last {
        let j = i - first;
        let x = 62 + 136 * (j % 2);
        let y = 414 + 43 * (j / 2);
        let c = colour(i);
        let size = if i < 100000000 { 17 } else { 8 };
        write!(s,r#"<g data-input="{i}"><rect x="{x}" y="{y}" width="125" height="35" rx="8" fill="{c}"/><text x="{}" y="{}" font-size="{size}" text-anchor="middle" font-weight="bold" fill="white">{i}</text></g>"#,x+62,y+24).unwrap();
    }
    label(
        &mut s,
        193.,
        567.,
        &format!("Inserts {first}–{last} of {n}"),
        BLUE,
    );
    let c = colour(first);
    let rhs = first.to_string();
    let (left, k) = if first == 1 {
        (BLUE, String::from("V"))
    } else {
        (colour(first - 1), (first - 1).to_string())
    };
    write!(s, r#"<g data-detail="{k}:{rhs}">"#).unwrap();
    match method {
        Strategy::Gibson => {
            write!(s,r##"<rect x="403" y="270" width="201" height="40" rx="6" fill="{left}"/><rect x="534" y="323" width="201" height="40" rx="6" fill="{c}"/><path d="M534 270h70v40h-70z M534 323h70v40h-70z" fill="#ffd47d"/><rect x="534" y="261" width="70" height="112" rx="5" stroke="#885214" stroke-dasharray="4 4" fill="none"/>
 <path d="M403 432h131v40H403z" fill="{left}"/><path d="M534 432h70v40h-70z" fill="#ffd47d"/><path d="M604 432h131v40H604z" fill="{c}"/>"##).unwrap();
            label(&mut s, 569., 297., "X", BLUE);
            label(&mut s, 569., 350., "X", BLUE);
            label(&mut s, 569., 459., "X", BLUE);
            label(&mut s, 468., 297., &k, "white");
            label(&mut s, 670., 350., &rhs, "white");
            label(&mut s, 569., 409., "One shared region", BLUE);
        }
        Strategy::GoldenGate => {
            write!(s,r#"<path fill="{left}" d="M396 280h116v22h29v28h-29v22H396z"/><path fill="{c}" d="M598 280h145v72H598v-22h29v-28h-29z"/>
 <path fill="{left}" d="M434 424h116v22h29v28h-29v22H434z"/><path fill="{c}" d="M550 424h145v72H550v-22h29v-28h-29z"/>"#).unwrap();
            label(&mut s, 456., 323., &k, "white");
            label(&mut s, 684., 323., &rhs, "white");
            label(&mut s, 569., 397., "Ligase seals the join", BLUE);
        }
    }
    s.push_str("</g>");
    label(&mut s, 570., 546., concept, BLUE);
    label(
        &mut s,
        980.,
        566.,
        if pages == 1 {
            "V = vector backbone"
        } else {
            "Grey arcs: other pages"
        },
        BLUE,
    );
    target(&mut s, n, first, last);
    write!(s,r##"<text x="44" y="636" font-size="20">{summary}</text>
<text x="44" y="687" font-size="22" font-weight="bold">Can the ring alone tell us which method was used?</text>
<text x="44" y="720" font-size="20">No. The map shows an intended arrangement, not the history or success of an experiment.</text>
<text x="44" y="770" font-size="16" fill="#536676">GENtle  /  Teaching schematic · One junction enlarged · Not to scale · Numbers indicate intended order, not DNA sequences</text></svg>"##).unwrap();
    Some(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn equal_targets_distinct_explanations() {
        for n in [1usize, 2, 3, 6, 7, 12, 13, 100] {
            for p in 0..n.div_ceil(PER_PAGE) {
                let g = page(Strategy::Gibson, n, p).unwrap();
                let t = page(Strategy::GoldenGate, n, p).unwrap();
                assert!(g.contains("One shared region") && t.contains("Ligase seals"));
                assert_eq!(
                    g.split_once("id=\"shared-target\"")
                        .unwrap()
                        .1
                        .split("</g>")
                        .next(),
                    t.split_once("id=\"shared-target\"")
                        .unwrap()
                        .1
                        .split("</g>")
                        .next()
                );
                assert_eq!(
                    g.matches("data-input=").count(),
                    PER_PAGE.min(n - p * PER_PAGE)
                );
                for i in p * PER_PAGE + 1..=n.min((p + 1) * PER_PAGE) {
                    assert_eq!(g.matches(&format!("data-input=\"{i}\"")).count(), 1);
                    assert_eq!(g.matches(&format!("data-part=\"{i}\"")).count(), 1);
                }
            }
        }
    }
    #[test]
    fn no_empty_or_out_of_range_pages() {
        for (n, p) in [(0, 0), (6, 1), (7, 2), (1, usize::MAX)] {
            assert!(page(Strategy::GoldenGate, n, p).is_none());
        }
    }
}
