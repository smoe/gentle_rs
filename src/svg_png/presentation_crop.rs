//! Trim white or transparent padding from comparison cards without resizing any pixels.

use gentle_render::plasmid_presentation::Background;
use resvg::tiny_skia::{IntRect, Pixmap};

pub(crate) fn crop_presentation_card(
    png: &[u8],
    padding: u32,
    background: Background,
) -> Result<Vec<u8>, String> {
    let image = Pixmap::decode_png(png).map_err(|error| error.to_string())?;
    let (width, height) = (image.width(), image.height());
    let mut left = width;
    let mut top = height;
    let mut right = 0;
    let mut bottom = 0;
    for (index, rgba) in image.data().chunks_exact(4).enumerate() {
        let is_blank = match background {
            Background::White => rgba == [255; 4],
            Background::Transparent => rgba[3] == 0,
        };
        if is_blank {
            continue;
        }
        let x = (index % width as usize) as u32;
        let y = (index / width as usize) as u32;
        left = left.min(x);
        right = right.max(x + 1);
        top = top.min(y);
        bottom = bottom.max(y + 1);
    }
    if right == 0 {
        return Err("The rendered card contains no visible content".into());
    }
    let x = left.saturating_sub(padding);
    let y = top.saturating_sub(padding);
    let right = right.saturating_add(padding).min(width);
    let bottom = bottom.saturating_add(padding).min(height);
    let rect = IntRect::from_xywh(x as i32, y as i32, right - x, bottom - y)
        .ok_or("Invalid bounds for presentation card crop")?;
    image
        .clone_rect(rect)
        .ok_or("Could not crop presentation card")?
        .encode_png()
        .map_err(|error| error.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn presentation_crop_keeps_the_same_ink_pixels_and_exact_margin() {
        let mut fixture = Pixmap::new(32, 24).unwrap();
        fixture.fill(resvg::tiny_skia::Color::WHITE);
        let ink = [7, 42, 80, 255];
        for (x, y) in [(7, 6), (19, 13)] {
            let offset = (y * 32 + x) * 4;
            fixture.data_mut()[offset..offset + 4].copy_from_slice(&ink);
        }
        let cropped =
            crop_presentation_card(&fixture.encode_png().unwrap(), 2, Background::White).unwrap();
        let cropped = Pixmap::decode_png(&cropped).unwrap();
        assert_eq!((cropped.width(), cropped.height()), (17, 12));
        let positions: Vec<_> = cropped
            .data()
            .chunks_exact(4)
            .enumerate()
            .filter_map(|(index, rgba)| (rgba == ink).then_some((index % 17, index / 17)))
            .collect();
        assert_eq!(positions, [(2, 2), (14, 9)]);
    }

    #[test]
    fn presentation_crop_keeps_white_and_antialiased_ink_on_transparency() {
        let mut fixture = Pixmap::new(32, 24).unwrap();
        // Opaque white is content, just like the partial coverage at a leader's edge.
        let white = [255; 4];
        let edge = [0, 0, 0, 96];
        for (x, y, rgba) in [(7, 6, white), (19, 13, edge)] {
            let offset = (y * 32 + x) * 4;
            fixture.data_mut()[offset..offset + 4].copy_from_slice(&rgba);
        }
        let cropped =
            crop_presentation_card(&fixture.encode_png().unwrap(), 2, Background::Transparent)
                .unwrap();
        let cropped = Pixmap::decode_png(&cropped).unwrap();
        assert_eq!((cropped.width(), cropped.height()), (17, 12));
        assert_eq!(&cropped.data()[..4], &[0; 4]);
        assert_eq!(&cropped.data()[(2 * 17 + 2) * 4..][..4], &white);
        assert_eq!(&cropped.data()[(9 * 17 + 14) * 4..][..4], &edge);
    }
}
