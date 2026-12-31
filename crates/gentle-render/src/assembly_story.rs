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
// Fixed teaching letters, not a design or a compatibility prediction.
fn pairs(s: &mut String, x: i32, y: i32, top: &str, bottom: &str, mismatch: bool) {
    let low = "TGAC";
    let high = if mismatch { "ACCG" } else { "ACTG" };
    for (i, (a, b)) in high.chars().zip(low.chars()).enumerate() {
        let u = x - 54 + 36 * i as i32;
        label(s, u as f64, y as f64, &a.to_string(), top);
        label(s, u as f64, (y + 48) as f64, &b.to_string(), bottom);
        if mismatch && i == 2 {
            label(s, u as f64, (y + 24) as f64, "×", "#b13835");
        } else {
            write!(
                s,
                r##"<path d="M{u} {}v20" stroke="#71948b" stroke-width="2"/>"##,
                y + 5
            )
            .unwrap();
        }
    }
}

/// A fixed close-up to read before the paged maps.
pub fn golden_gate_closeup() -> String {
    let mut s = String::from(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="800" viewBox="0 0 1200 800" font-family="DejaVu Sans" fill="#193955">
<title>Golden Gate: where do the matching ends come from?</title>
<rect width="1200" height="800" fill="#f3f5f2"/>
<text x="44" y="46" font-weight="bold" font-size="18" fill="#11776c">GENtle   /   GOLDEN GATE                                    ONE JUNCTION   /   ILLUSTRATIVE BASES</text>
<text x="42" y="103" font-weight="bold" font-size="43">Where do the matching ends come from?</text>
<g font-size="20"><text x="44" y="145">The matching regions are present before cutting. They can come from an existing vector and from</text>
<text x="44" y="174">extra bases carried by a PCR primer. Copying the DNA makes the added region double-stranded.</text></g>
<rect x="38" y="198" width="1124" height="291" rx="18" fill="white"/>
<rect x="38" y="508" width="1124" height="226" rx="18" fill="white"/>"##,
    );
    let red = colour(1);
    let grey = "#788591";
    label(
        &mut s,
        600.,
        232.,
        "1   Before cutting   /   vertical marks show the two cuts on each duplex",
        BLUE,
    );
    for (x, is_left) in [(306, true), (894, false)] {
        let (top, bot) = if is_left { (grey, BLUE) } else { (red, grey) };
        let (l, r) = if is_left { (BLUE, grey) } else { (grey, red) };
        for (dy, lend, rend) in [(0, "5′", "3′"), (48, "3′", "5′")] {
            let y = 281 + dy;
            label(&mut s, (x - 220) as f64, y as f64, lend, l);
            label(&mut s, (x + 220) as f64, y as f64, rend, r);
            write!(s,r##"<path d="M{} {}h116" stroke="{l}" stroke-width="6"/><path d="M{} {}h116" stroke="{r}" stroke-width="6"/><path d="M{} {}v30" stroke="#c37a12" stroke-width="4"/>"##,x-194,y-6,x+78,y-6,x+if dy==0{-72}else{72},y-21).unwrap();
        }
        pairs(&mut s, x, 281, top, bot, false);
        let y = 411;
        let site = x + if is_left { 136 } else { -136 };
        label(&mut s, site as f64, 306., "BsaI site", grey);
        let (dx, color, letters, row) = if is_left {
            (1, BLUE, "TGAC", 459.)
        } else {
            (-1, red, "ACTG", 411.)
        };
        for dy in [0, 48] {
            write!(
                s,
                r#"<path d="M{} {}h116" stroke="{color}" stroke-width="6"/>"#,
                x + if is_left { -194 } else { 78 },
                y + dy - 6
            )
            .unwrap();
        }
        for (i, base) in letters.chars().enumerate() {
            label(
                &mut s,
                (x - 54 + 36 * i as i32) as f64,
                row,
                &base.to_string(),
                color,
            );
        }
        label(&mut s, (x + dx * 90) as f64, row, "5′", color);
        label(
            &mut s,
            (x + if is_left { -53 } else { 53 }) as f64,
            if is_left { 411. } else { 459. },
            "3′",
            color,
        );
    }
    label(
        &mut s,
        600.,
        373.,
        "2   BsaI cuts outside its recognition site. Grey leaves; the coloured 5′ ends remain.",
        BLUE,
    );
    for (x, bad, title, note) in [
        (
            306,
            false,
            "3   Pair the exposed strands",
            "A pairs with T. C pairs with G.",
        ),
        (
            894,
            true,
            "What if one letter changes?",
            "Same length and polarity, but C faces A.",
        ),
    ] {
        label(&mut s, x as f64, 552., title, BLUE);
        pairs(&mut s, x, 604, red, BLUE, bad);
        label(&mut s, (x - 102) as f64, 604., "5′", red);
        label(&mut s, (x + 102) as f64, 652., "5′", BLUE);
        label(&mut s, x as f64, 697., note, BLUE);
    }
    label(
        &mut s,
        600.,
        773.,
        "Pairing aligns the strands. Ligase seals the backbone. The cut exposes the match; it does not create it.",
        BLUE,
    );
    s.push_str("</svg>");
    s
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
            "Reading the ends",
            "Ligase seals the paired join.",
            "A Type IIS cut exposes bases already present in the DNA. Pairing depends on their order, not the outline.",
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
            label(
                &mut s,
                570.,
                259.,
                &format!("{k}  →  {rhs}    /    illustrative junction"),
                BLUE,
            );
            label(&mut s, 570., 299., "Two exposed 5′ ends", BLUE);
            label(&mut s, 570., 339., "5′   A C T G   →", c);
            label(&mut s, 570., 375., "←   T G A C   5′", left);
            label(&mut s, 570., 418., "Read down each column", BLUE);
            pairs(&mut s, 570, 454, c, left, false);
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
    fn one_deliberate_mismatch_and_two_recognition_sites() {
        let svg = golden_gate_closeup();
        assert_eq!(svg.matches(">×</text>").count(), 1);
        assert_eq!(svg.matches(">BsaI site</text>").count(), 2);
        for (x, expected) in [(306, "ACTGTGAC"), (894, "ACCGTGAC")] {
            for (i, ch) in expected.chars().enumerate() {
                let column = x - 54 + 36 * (i % 4) as i32;
                let row = if i < 4 { 604 } else { 652 };
                assert!(svg.lines().flat_map(|line| line.split("<text ")).any(|t| {
                    t.starts_with(&format!("x=\"{column}.00\" y=\"{row}.00\""))
                        && t.contains(&format!(">{ch}</text>"))
                }));
            }
        }
    }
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
