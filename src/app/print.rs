//! Printing. Phloem lays the text, alignment or tree out as a page and opens it in the
//! web browser with its print window, which has a preview, the choice of printer and
//! pages, and saving as PDF on every system.

use std::fmt::Write;
use std::path::PathBuf;

use egui::Color32;

use super::aln_view::AlnView;
use super::editor::{self, Highlight};
use super::style::{self, residue_color, Palette};
use crate::seq::formats::SET_BASE;
use crate::text::Document;

#[derive(serde::Serialize, serde::Deserialize, Clone, PartialEq, Debug)]
#[serde(default)]
pub struct Options {
    /// In points.
    pub size: f32,
    pub colors: bool,
    pub line_numbers: bool,
    pub landscape: bool,
    /// File name and page numbers on every page.
    pub header: bool,
    /// Alignment columns in a row of the page; 0 for as many as fit.
    pub columns: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options { size: 9.0, colors: true, line_numbers: true, landscape: false, header: true, columns: 0 }
    }
}

/// More pages than this are refused: browsers stall on them.
pub const MOST_PAGES: usize = 1000;
/// Width of a letter of the fonts used, relative to its size.
const LETTER: f32 = 0.602;
const LINE: f32 = 1.3;
/// What to print in the browser's window: its margins are 15 mm.
const SCRIPT: &str = "<script>addEventListener('load',()=>setTimeout(()=>print(),150))</script>";

impl Options {
    /// Printable width and height in points, for the smaller of A4 and Letter.
    fn page(&self) -> (f32, f32) {
        let (w, h) = (510.0, 705.0);
        if self.landscape { (h, w) } else { (w, h) }
    }

    fn lines_per_page(&self) -> usize {
        (self.page().1 / (self.size * LINE)) as usize
    }

    fn letters_per_line(&self) -> usize {
        (self.page().0 / (self.size * LETTER)) as usize
    }

    /// Alignment columns per row beside names of `names` letters.
    pub fn columns_for(&self, names: usize) -> usize {
        if self.columns > 0 {
            return self.columns;
        }
        // Round down to tens, which are easier to count.
        let n = self.letters_per_line().saturating_sub(names + 2).max(10);
        n / 10 * 10
    }
}

pub fn pages_of_text(t: &Document, range: (usize, usize), o: &Options) -> usize {
    let lines = t.line_of(range.1) - t.line_of(range.0) + 1;
    let wide = o.letters_per_line().max(1);
    // Wrapped lines: at least what the letters take.
    lines.max((range.1 - range.0) / wide).div_ceil(o.lines_per_page().max(1))
}

fn name_width(v: &AlnView, rows: (usize, usize)) -> usize {
    v.aln.names[rows.0..=rows.1].iter().map(|n| n.chars().count()).max().unwrap_or(0).min(36)
}

pub fn pages_of_alignment(v: &AlnView, part: (usize, usize, usize, usize), o: &Options) -> usize {
    let (r0, r1, c0, c1) = part;
    let rows = (c1 - c0 + 1).div_ceil(o.columns_for(name_width(v, (r0, r1))));
    (rows * (r1 - r0 + 3)).div_ceil(o.lines_per_page().max(1))
}

fn escape(s: &str, out: &mut String) {
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            c => out.push(c),
        }
    }
}

/// A string for the style sheet.
fn css_string(s: &str) -> String {
    s.chars().map(|c| if c.is_alphanumeric() || c == ' ' { c.to_string() } else { format!("\\{:x} ", c as u32) }).collect()
}

/// Colors used, each a class of the style sheet.
#[derive(Default)]
struct Colors(Vec<(Color32, Option<Color32>)>);

impl Colors {
    fn class(&mut self, c: (Color32, Option<Color32>)) -> usize {
        self.0.iter().position(|x| *x == c).unwrap_or_else(|| {
            self.0.push(c);
            self.0.len() - 1
        })
    }

    fn css(&self) -> String {
        let hex = |c: Color32| format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b());
        let mut s = String::new();
        for (i, (c, bg)) in self.0.iter().enumerate() {
            let bg = bg.map(|b| format!(";background:{}", hex(b))).unwrap_or_default();
            let _ = writeln!(s, ".c{}{{color:{}{}}}", i, hex(*c), bg);
        }
        s
    }
}

fn document(name: &str, o: &Options, css: &str, body: &str) -> String {
    let mut title = String::new();
    escape(name, &mut title);
    let header = if o.header {
        format!(
            "@top-left{{content:\"{}\";font:8pt sans-serif;color:#555}}@bottom-right{{content:counter(page) \" / \" counter(pages);font:8pt sans-serif;color:#555}}",
            css_string(name)
        )
    } else {
        String::new()
    };
    format!(
        "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><title>{}</title>\n<style>\n@page{{size:{};margin:15mm;{}}}\n*{{-webkit-print-color-adjust:exact;print-color-adjust:exact}}\nbody{{margin:0;background:#fff;color:#000;font:{}pt/{} Consolas,Menlo,\"DejaVu Sans Mono\",\"Courier New\",monospace;font-variant-ligatures:none}}\n@media screen{{body{{margin:15mm}}}}\ni{{font-style:normal}}\n{}</style></head>\n<body>\n{}</body></html>\n",
        title,
        if o.landscape { "landscape" } else { "portrait" },
        header,
        o.size,
        LINE,
        css,
        body
    )
}

/// The lines with bytes in `range`, as they look on a light background.
pub fn text(name: &str, t: &Document, hl: &Highlight, range: (usize, usize), o: &Options) -> String {
    let pal: Palette = style::palette(false);
    let (l0, l1) = (t.line_of(range.0), t.line_of(range.1));
    // A selection that ends at the start of a line leaves that line out, and so does the
    // line break at the end of a file.
    let l1 = if l1 > l0 && range.1 == t.line_start(l1) { l1 - 1 } else { l1 };
    let digits = if o.line_numbers { (l1 + 1).to_string().len() } else { 0 };
    let mut colors = Colors::default();
    let mut body = String::new();
    editor::styled(t, hl, &pal, l0, l1, |line, start, runs| {
        body.push_str("<div>");
        if o.line_numbers {
            let _ = write!(body, "<b>{}</b>", line + 1);
        }
        for (at, s, c) in runs {
            // The parts of the first and last line that are selected.
            let part: String = s.chars().zip(at).filter(|(_, &b)| (range.0..range.1).contains(&(start + b))).map(|x| x.0).collect();
            if part.is_empty() {
                continue;
            }
            if o.colors && *c != (pal.text, None) {
                let _ = write!(body, "<i class=c{}>", colors.class(*c));
                escape(&part, &mut body);
                body.push_str("</i>");
            } else {
                escape(&part, &mut body);
            }
        }
        // An empty line still takes a line.
        body.push_str("&#8203;</div>\n");
    });
    let indent = if o.line_numbers { digits + 2 } else { 0 };
    let css = format!(
        "div{{white-space:pre-wrap;overflow-wrap:anywhere;padding-left:{0}ch;text-indent:-{0}ch}}\nb{{display:inline-block;width:{1}ch;margin-right:2ch;text-indent:0;text-align:right;font-weight:normal;color:#888}}\n{2}",
        indent,
        digits,
        colors.css()
    );
    document(name, o, &css, &body)
}

/// Rows and columns `part` of the alignment, in rows that fit the page.
pub fn alignment(name: &str, v: &AlnView, part: (usize, usize, usize, usize), o: &Options) -> String {
    let (r0, r1, c0, c1) = part;
    let names = name_width(v, (r0, r1));
    let width = o.columns_for(names);
    let dark = Color32::BLACK;
    let mut colors = Colors::default();
    let mut body = String::new();
    let mut from = c0;
    while from <= c1 {
        let to = (from + width - 1).min(c1);
        // Column numbers over every tenth column, where there is room.
        let mut ruler = String::new();
        for c in (from..=to).filter(|c| (c + 1) % 10 == 0) {
            let n = (c + 1).to_string();
            let end = c - from + 1;
            if end >= n.len() + ruler.len() + (!ruler.is_empty()) as usize {
                ruler += &" ".repeat(end - n.len() - ruler.len());
                ruler += &n;
            }
        }
        let _ = writeln!(body, "<pre><b>{}{}</b>", " ".repeat(names + 2), ruler);
        for r in r0..=r1 {
            let short: String = v.aln.names[r].chars().take(names).collect();
            let pad = names + 2 - short.chars().count();
            escape(&short, &mut body);
            body.push_str(&" ".repeat(pad));
            let mut run: (Option<Color32>, String) = (None, String::new());
            let mut flush = |run: &mut (Option<Color32>, String), body: &mut String| {
                match run.0 {
                    Some(bg) if !run.1.is_empty() => {
                        let _ = write!(body, "<i class=c{}>", colors.class((dark, Some(bg))));
                        escape(&run.1, body);
                        body.push_str("</i>");
                    }
                    _ => escape(&run.1, body),
                }
                run.1.clear();
            };
            for c in from..=to {
                let Some(b) = v.aln.get(r, c) else { break };
                let bg = if o.colors { residue_color(b, v.seq_type) } else { None };
                if bg != run.0 {
                    flush(&mut run, &mut body);
                    run.0 = bg;
                }
                run.1.push(if b >= SET_BASE { '&' } else { b as char });
            }
            flush(&mut run, &mut body);
            body.push('\n');
        }
        body.push_str("</pre>\n");
        from = to + 1;
    }
    // A row of the alignment stays on one page unless it is longer than a page.
    let css = format!("pre{{font:inherit;margin:0 0 {}em;break-inside:avoid}}\nb{{font-weight:normal;color:#888}}\n{}", LINE, colors.css());
    document(name, o, &css, &body)
}

/// A drawing in SVG, as large as the page allows.
pub fn picture(name: &str, svg: &str, o: &Options) -> String {
    document(name, o, "svg{display:block;width:100%;height:auto;max-height:255mm}\n", svg)
}

/// Pages made, removed when Phloem closes.
#[derive(Default)]
pub struct Printer {
    files: Vec<PathBuf>,
}

impl Printer {
    /// Writes the page and opens it in the web browser.
    pub fn open(&mut self, page: &str) -> Result<(), String> {
        let page = page.replacen("</body>", &format!("{}</body>", SCRIPT), 1);
        let dir = std::env::temp_dir();
        let p = dir.join(format!("phloem-print-{}-{}.html", std::process::id(), self.files.len()));
        std::fs::write(&p, page).map_err(|e| format!("Could not write the page to print: {}", e))?;
        self.files.push(p.clone());
        webbrowser::open(&p.to_string_lossy()).map_err(|e| format!("Could not open the web browser to print: {}", e))
    }
}

impl Drop for Printer {
    fn drop(&mut self) {
        for f in &self.files {
            let _ = std::fs::remove_file(f);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::formats::{self, Format};

    /// What the page shows, without its markup.
    fn shown(page: &str) -> String {
        let body = page.split("<body>\n").nth(1).unwrap().split("</body>").next().unwrap();
        let s = regex::Regex::new("<[^>]*>").unwrap().replace_all(body, "").replace("&#8203;", "");
        s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"").replace("&amp;", "&")
    }

    #[test]
    fn text_prints_as_written() {
        let src = "# A <b> & \"c\"\n\nx = 1 # é\nlast\n";
        let t = Document::from_bytes(src.as_bytes().to_vec());
        let hl = Highlight { format: Some(Format::Python), syntax: true, ..Default::default() };
        let plain = Options { line_numbers: false, ..Default::default() };
        let page = text("a\"b</style>.py", &t, &hl, (0, t.len()), &plain);
        assert_eq!(shown(&page), src);
        assert!(page.contains("<i class=c0># A &lt;b&gt;") && page.contains(".c0{color:#4e7a3c}"), "{}", page);
        assert_eq!(page.matches("</style>").count(), 1);
        assert!(!text("a", &t, &hl, (0, t.len()), &Options { colors: false, ..plain.clone() }).contains("<i"));
        // Numbers are those of the file, and only the selection is printed.
        let a = src.find("1 #").unwrap();
        let page = text("a", &t, &hl, (a, a + 10), &Options::default());
        assert_eq!(shown(&page), "31 # é\n4last\n".replace("4last", "4las"));
        assert_eq!(shown(&text("a", &t, &hl, (0, src.find("x =").unwrap()), &plain)), "# A <b> & \"c\"\n\n");
        assert_eq!(pages_of_text(&t, (0, t.len()), &plain), 1);
    }

    #[test]
    fn alignments_are_cut_into_rows() {
        let seq = "ACGT".repeat(30);
        let a = formats::parse(format!(">one\n{}\n>a_long_name\n{}\n", seq, seq.replace('A', "-")).as_bytes(), Format::Fasta).unwrap();
        let v = AlnView::new(a, 1);
        let o = Options { columns: 50, ..Default::default() };
        let s = shown(&alignment("x", &v, (0, 1, 0, 119), &o));
        let lines: Vec<&str> = s.lines().collect();
        assert_eq!(lines[0], format!("{}        10        20        30        40        50", " ".repeat(13)));
        assert_eq!(lines[1], format!("one{}{}", " ".repeat(10), &seq[..50]));
        assert!(lines[2].starts_with("a_long_name  -CGT"));
        assert_eq!(s.matches("one").count(), 3);
        // A part: its own columns and rows.
        let s = shown(&alignment("x", &v, (0, 0, 4, 11), &o));
        assert_eq!(s.trim_end().lines().last().unwrap(), "one  ACGTACGT");
        assert!(s.starts_with("         10") && !s.contains("a_long"), "{}", s);
        assert_eq!(Options::default().columns_for(11) % 10, 0);
    }
}
