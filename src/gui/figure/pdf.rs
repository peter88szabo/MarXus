//! Small, single-page vector PDF backend for Figure. The scene uses the
//! uncompressed operators of ISO 32000-1 (paths, device RGB, embedded CIDFont
//! with Identity-H mapping, UTF-16 ToUnicode). No user text is PDF syntax.
//! Page size is specified in physical inches and PDF points (72 per inch).
use super::*;
use std::collections::BTreeMap;
use std::fmt::Write as _;

/// Byte counts in PDF streams exclude the newline before endstream. Font
/// programs are binary and are never passed through UTF-8 conversion.
fn stream(attrs: &str, data: &[u8]) -> Vec<u8> {
    let mut bytes = format!("<< /Length {} {attrs} >>\nstream\n", data.len()).into_bytes();
    bytes.extend(data);
    bytes.extend(b"\nendstream");
    bytes
}

/// Append a Type0 font and its four dependencies. The CID is the original
/// glyph index, so one font file suffices even for Greek and subscript glyphs.
/// Widths must use PDF's 1000-unit em independently of the TTF's units/em.
fn add_font(objects: &mut Vec<Vec<u8>>, bold: bool, chars: &BTreeMap<u16, char>) {
    let font = face(bold);
    let bytes = font_bytes(bold);
    let name = if bold {
        "MarXusUI-Bold"
    } else {
        "MarXusUI-Regular"
    };
    let base = objects.len() + 1;
    let scale = 1000. / font.units_per_em() as f32;
    let scaled = |v: i16| (v as f32 * scale).round() as i32;
    let b = font.global_bounding_box();
    let mut widths = String::new();
    let mut map = String::from(
        "/CIDInit /ProcSet findresource begin\n12 dict begin\nbegincmap\n/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def\n/CMapName /MarXusUnicode def\n/CMapType 2 def\n1 begincodespacerange\n<0000> <FFFF>\nendcodespacerange\n",
    );
    // A block of at most 100 mappings is portable to older readers.
    let entries: Vec<_> = chars.iter().collect();
    for group in entries.chunks(100) {
        writeln!(map, "{} beginbfchar", group.len()).unwrap();
        for &(&id, &ch) in group {
            let w = font
                .glyph_hor_advance(ttf_parser::GlyphId(id))
                .unwrap_or_default();
            write!(widths, "{id} [{:.3}] ", w as f32 * scale).unwrap();
            write!(map, "<{id:04X}> <").unwrap();
            for cp in ch.encode_utf16(&mut [0; 2]) {
                write!(map, "{cp:04X}").unwrap();
            }
            map.push_str(">\n");
        }
        map.push_str("endbfchar\n");
    }
    map.push_str("endcmap\nCMapName currentdict /CMap defineresource pop\nend\nend");
    objects.push(
        format!(
            "<< /Type /Font /Subtype /Type0 /BaseFont /{name} /Encoding /Identity-H /DescendantFonts [{} 0 R] /ToUnicode {} 0 R >>",
            base + 1,
            base + 4
        )
        .into_bytes(),
    );
    objects.push(
        format!(
            "<< /Type /Font /Subtype /CIDFontType2 /BaseFont /{name} /CIDSystemInfo << /Registry (Adobe) /Ordering (Identity) /Supplement 0 >> /FontDescriptor {} 0 R /CIDToGIDMap /Identity /W [{widths}] >>",
            base + 2
        )
        .into_bytes(),
    );
    objects.push(
        format!(
            "<< /Type /FontDescriptor /FontName /{name} /Flags 32 /FontBBox [{} {} {} {}] /Ascent {} /Descent {} /CapHeight {} /StemV {} /ItalicAngle 0 /FontFile2 {} 0 R >>",
            scaled(b.x_min),
            scaled(b.y_min),
            scaled(b.x_max),
            scaled(b.y_max),
            scaled(font.ascender()),
            scaled(font.descender()),
            scaled(font.capital_height().unwrap_or(font.ascender())),
            if bold { 120 } else { 80 },
            base + 3
        )
        .into_bytes(),
    );
    objects.push(stream(&format!("/Length1 {}", bytes.len()), bytes));
    objects.push(stream("", map.as_bytes()));
}

/// Write an opaque color. The two operators set the fill or stroke color
/// respectively, so changing a label cannot change any subsequent line.
fn color(out: &mut String, c: Color32, stroke: bool) {
    writeln!(
        out,
        "{:.4} {:.4} {:.4} {}",
        c.r() as f32 / 255.,
        c.g() as f32 / 255.,
        c.b() as f32 / 255.,
        if stroke { "RG" } else { "rg" }
    )
    .unwrap();
}

/// Convert screen geometry to PDF. A page transform flips the y axis once.
/// Text matrices undo that flip locally, including for a vertical axis.
/// For a physical sheet use its two inch dimensions directly (72 pt/in)
/// rather than round-tripping the height through the logical scale.
pub(super) fn encode(fig: &Figure, inches: f32) -> Vec<u8> {
    let w = inches * 72.;
    let s = w / fig.size.x;
    let h = fig.paper_inches.map_or(s * fig.size.y, |d| d.y * 72.);
    let mut out = format!("q\n{s:.9} 0 0 -{s:.9} 0 {h:.5} cm\n1 J 1 j\n");
    let mut fonts = [BTreeMap::new(), BTreeMap::new()];
    for mark in &fig.marks {
        match mark {
            Mark::Path(ps, stroke) => {
                color(&mut out, stroke.color, true);
                writeln!(out, "{} w\n{:.4} {:.4} m", stroke.width, ps[0].x, ps[0].y).unwrap();
                for p in &ps[1..] {
                    writeln!(out, "{:.4} {:.4} l", p.x, p.y).unwrap();
                }
                out.push_str("S\n");
            }
            Mark::Cubic([a, b, c, d], stroke) => {
                color(&mut out, stroke.color, true);
                writeln!(
                    out,
                    "{} w\n{} {} m {} {} {} {} {} {} c S",
                    stroke.width, a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y
                )
                .unwrap();
            }
            Mark::Box(r, c) => {
                color(&mut out, *c, false);
                writeln!(
                    out,
                    "{} {} {} {} re f",
                    r.left(),
                    r.top(),
                    r.width(),
                    r.height()
                )
                .unwrap();
            }
            Mark::Disc(p, r, c) => {
                color(&mut out, *c, false);
                // Four tangent-matched quarter circles. The cubic coefficient
                // 4/3 tan(pi/8) has a <0.03% radial error at any marker size.
                let k = 0.552_284_8;
                let mut v = vec2(*r, 0.);
                writeln!(out, "{:.4} {:.4} m", p.x + r, p.y).unwrap();
                for _ in 0..4 {
                    let t = vec2(-v.y, v.x);
                    let a = *p + v + t * k;
                    let b = *p + t + v * k;
                    let d = *p + t;
                    writeln!(
                        out,
                        "{:.4} {:.4} {:.4} {:.4} {:.4} {:.4} c",
                        a.x, a.y, b.x, b.y, d.x, d.y
                    )
                    .unwrap();
                    v = t;
                }
                out.push_str("f\n");
            }
            Mark::Text(t) => {
                color(&mut out, t.color, false);
                let base = t.baseline();
                let m = if t.vertical { "0 -1 -1 0" } else { "1 0 0 -1" };
                let f = t.bold as usize;
                write!(out, "BT /F{f} {} Tf {m} {} {} Tm <", t.size, base.x, base.y).unwrap();
                for ch in t.text.chars() {
                    let id = face(t.bold).glyph_index(ch).expect("preflighted font").0;
                    fonts[f].insert(id, ch);
                    write!(out, "{id:04X}").unwrap();
                }
                out.push_str("> Tj ET\n");
            }
        }
    }
    out.push_str("Q\n");
    let mut objects = vec![
        b"<< /Type /Catalog /Pages 2 0 R >>".to_vec(),
        b"<< /Type /Pages /Count 1 /Kids [3 0 R] >>".to_vec(),
        format!("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w:.5} {h:.5}] /Resources << /Font << /F0 5 0 R /F1 10 0 R >> >> /Contents 4 0 R >>")
            .into_bytes(),
        stream("", out.as_bytes()),
    ];
    add_font(&mut objects, false, &fonts[0]);
    add_font(&mut objects, true, &fonts[1]);
    // Cross references address raw bytes, including the binary marker.
    let mut bytes = b"%PDF-1.5\n%\xE2\xE3\xCF\xD3\n".to_vec();
    let n = objects.len() + 1;
    let mut index = format!("xref\n0 {n}\n0000000000 65535 f \n");
    for (i, obj) in objects.into_iter().enumerate() {
        writeln!(index, "{:010} 00000 n ", bytes.len()).unwrap();
        bytes.extend(format!("{} 0 obj\n", i + 1).bytes());
        bytes.extend(obj);
        bytes.extend(b"\nendobj\n");
    }
    let start = bytes.len();
    bytes.extend(
        format!("{index}trailer\n<< /Size {n} /Root 1 0 R >>\nstartxref\n{start}\n%%EOF\n").bytes(),
    );
    bytes
}
