//! Fonts installed on the computer, for the text and for menus and windows.

use std::collections::BTreeMap;
use std::path::PathBuf;

use ab_glyph::{Font, FontRef};
use egui::{FontData, FontDefinitions, FontFamily};

/// A font to use in place of the one that comes with Phloem.
#[derive(serde::Serialize, serde::Deserialize, Clone, PartialEq, Debug)]
pub struct Choice {
    pub family: String,
    pub path: PathBuf,
    /// Which font of a collection file.
    pub index: u32,
}

pub struct Installed {
    pub font: Choice,
    /// Every letter takes the same width, as the text and alignment views need.
    pub fixed: bool,
}

/// Reads a font. None unless it has the letters of English.
fn parse(data: &[u8], index: u32) -> Option<FontRef<'_>> {
    let f = FontRef::try_from_slice_and_index(data, index).ok()?;
    "AMaz09>-.".chars().all(|c| f.glyph_id(c).0 != 0).then_some(f)
}

fn is_fixed(f: &FontRef) -> bool {
    let w = |c| f.h_advance_unscaled(f.glyph_id(c));
    "iMW.-0".chars().all(|c| (w(c) - w('m')).abs() < 0.5)
}

/// The families installed on this computer, each with its most regular font. Takes a
/// moment: run it in the background.
pub fn installed() -> Vec<Installed> {
    use fontdb::{Database, Source, Stretch, Style};
    let mut db = Database::new();
    db.load_system_fonts();
    let mut best: BTreeMap<String, (u32, fontdb::ID)> = BTreeMap::new();
    for f in db.faces() {
        let Some((name, _)) = f.families.first() else { continue };
        // Names that start with '.' or '@' are internal or for vertical text.
        if name.starts_with(['.', '@']) {
            continue;
        }
        let off = (f.weight.0 as i32 - 400).unsigned_abs() + 1000 * (f.style != Style::Normal) as u32 + 500 * (f.stretch != Stretch::Normal) as u32;
        let e = best.entry(name.clone()).or_insert((off, f.id));
        if off < e.0 {
            *e = (off, f.id);
        }
    }
    let mut out: Vec<Installed> = best
        .into_iter()
        .filter_map(|(family, (_, id))| {
            let path = match db.face_source(id)?.0 {
                Source::File(p) | Source::SharedFile(p, _) => p,
                Source::Binary(_) => return None,
            };
            let (index, fixed) = db.with_face_data(id, |data, index| Some((index, is_fixed(&parse(data, index)?))))??;
            Some(Installed { font: Choice { family, path, index }, fixed })
        })
        .collect();
    out.sort_by_key(|f| f.font.family.to_lowercase());
    out
}

/// The fonts of the app with the chosen ones first. Phloem's own fonts stay behind them
/// for characters they lack. Also says which could not be used.
pub fn definitions(text: Option<&Choice>, menus: Option<&Choice>) -> (FontDefinitions, Vec<String>) {
    let mut fonts = FontDefinitions::default();
    // Arrows and a few other symbols are only in the monospace font.
    if let Some(p) = fonts.families.get_mut(&FontFamily::Proportional) {
        p.push("Hack".to_owned());
    }
    let mut problems = Vec::new();
    for (choice, family) in [(text, FontFamily::Monospace), (menus, FontFamily::Proportional)] {
        let Some(c) = choice else { continue };
        let fixed = family == FontFamily::Monospace;
        let data = std::fs::read(&c.path).unwrap_or_default();
        if !parse(&data, c.index).map_or(false, |f| !fixed || is_fixed(&f)) {
            problems.push(format!("The font {} could not be read, so Phloem's own is used", c.family));
            continue;
        }
        let mut d = FontData::from_owned(data);
        d.index = c.index;
        let key = format!("chosen {:?}", family);
        fonts.font_data.insert(key.clone(), d);
        fonts.families.entry(family).or_default().insert(0, key);
    }
    (fonts, problems)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unusable_fonts_are_left_out() {
        let bad = Choice { family: "Nothing".into(), path: "no such file.ttf".into(), index: 0 };
        let (f, problems) = definitions(Some(&bad), Some(&bad));
        assert_eq!(problems.len(), 2);
        assert!(!f.font_data.keys().any(|k| k.starts_with("chosen")));
    }

    #[test]
    fn installed_fonts_can_be_used() {
        // Computers that run the tests may have no fonts.
        let all = installed();
        for f in all.iter().filter(|f| f.fixed).take(5).chain(all.iter().take(5)) {
            let (d, problems) = definitions(f.fixed.then_some(&f.font), Some(&f.font));
            assert!(problems.is_empty(), "{:?}", problems);
            let ctx = egui::Context::default();
            ctx.set_fonts(d);
            let _ = ctx.run(Default::default(), |ctx| {
                let w = |s: &str| ctx.fonts(|x| x.layout_no_wrap(s.into(), egui::FontId::monospace(14.0), egui::Color32::WHITE).size().x);
                assert!((w("iiiiiiiiii") - w("MMMMMMMMMM")).abs() < 1.0, "{}", f.font.family);
            });
        }
    }
}
