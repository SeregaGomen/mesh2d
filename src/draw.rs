use std::fs;
use crate::mesh::{Mesh, Point};

pub fn draw_mesh(mesh: &Mesh, w: u32, h: u32, svg_name: &str) -> std::io::Result<()> {
    let (min, max) = mesh.pts.iter().fold(
        (Point::new(f64::INFINITY, f64::INFINITY), Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY)),
        |(min, max), &p| {
            (Point::new(min.x.min(p.x), min.y.min(p.y)), Point::new(max.x.max(p.x), max.y.max(p.y)))
        },
    );

    let size = Point::new(max.x - min.x, max.y - min.y);
    let center = Point::new((min.x + max.x) / 2.0, (min.y + max.y) / 2.0);
    let mut svg = format!(
        "<svg xmlns='http://www.w3.org/2000/svg' width='{}' height='{}'>\n",
        w as f64,
        h as f64
    );

    for t in &mesh.tris {
        let idx = [t.0, t.1, t.2];
        for i in [0, 1, 2] {
            svg.push_str(
                &format!(
                    "<line stroke='#36c' x1='{}' y1='{}' x2='{}' y2='{}'",
                    (mesh.pts[idx[i]].x - center.x) * w as f64 / size.x * 0.9 + w as f64 / 2.0,
                    h as f64 / 2.0 - (mesh.pts[idx[i]].y - center.y) * h as f64 / size.y * 0.9,
                    (mesh.pts[if i == 2 { idx[0] } else { idx[i + 1] }].x - center.x) * 
                        w as f64 / size.x * 0.9 + w as f64 / 2.0,
                    h as f64 / 2.0 - (mesh.pts[if i == 2 { idx[0] } else 
                    { idx[i + 1] }].y - center.y) * h as f64 / size.y * 0.9,
                )
            );
            svg.push_str("/>\n");
        }
    }
    for b in &mesh.bdry {
        svg.push_str(
            &format!(
                "<line stroke='crimson' x1='{}' y1='{}' x2='{}' y2='{}'",
                (mesh.pts[b.0].x - center.x) * w as f64 / size.x * 0.9 + w as f64 / 2.0,
                h as f64 / 2.0 - (mesh.pts[b.0].y - center.y) * h as f64 / size.y * 0.9,
                (mesh.pts[b.1].x - center.x) * w as f64 / size.x * 0.9 + w as f64 / 2.0,
                h as f64 / 2.0 - (mesh.pts[b.1].y - center.y) * h as f64 / size.y * 0.9,
            )
        );
        svg.push_str("/>\n");
    }
    svg.push_str("</svg>\n");
    fs::write(svg_name, svg)
}

