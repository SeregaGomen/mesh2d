use gif::{Encoder, Frame, Repeat};
use image::{ImageBuffer, Rgb, RgbImage};
use std::fs;
use crate::mesh::{Mesh, Point};

fn min_max_coord(pts: &Vec<Point>) -> (Point, Point) {
    pts.iter().fold(
        (Point::new(f64::INFINITY, f64::INFINITY), Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY)),
        |(min, max), &p| {
            (Point::new(min.x.min(p.x), min.y.min(p.y)), Point::new(max.x.max(p.x), max.y.max(p.y)))
        },
    )
}

pub fn draw_mesh(mesh: &Mesh, w: u32, h: u32, svg_name: &str) -> std::io::Result<()> {
    let (min, max) = min_max_coord(&mesh.pts);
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

#[allow(dead_code)]
fn draw_line(img: &mut ImageBuffer<Rgb<u8>, Vec<u8>>, x0: i32, y0: i32, x1: i32, y1: i32, color: Rgb<u8>) {
    let (mut x0, mut y0) = (x0, y0);
    let (dx, dy) = ((x1 - x0).abs(), -(y1 - y0).abs());
    let (sx, sy) = (if x0 < x1 { 1 } else { -1 }, if y0 < y1 { 1 } else { -1 });
    let mut err = dx + dy;

    loop {
        //if x0 >= 0 && y0 >= 0 && x0 < img.width() as i32 && y0 < img.height() as i32 {
            img.put_pixel(x0 as u32, y0 as u32, color);
        //}

        if x0 == x1 && y0 == y1 {
            break;
        }

        let e2 = 2 * err;

        if e2 >= dy {
            err += dy;
            x0 += sx;
        }

        if e2 <= dx {
            err += dx;
            y0 += sy;
        }
    }
}

#[allow(dead_code)]
fn draw_circle(img: &mut ImageBuffer<Rgb<u8>, Vec<u8>>, cx: i32, cy: i32, r: i32, color: Rgb<u8>) {
    for y in -r..=r {
        for x in -r..=r {
            if x * x + y * y <= r * r {
                let px = cx + x;
                let py = cy + y;

                //if px >= 0 && py >= 0 && px < img.width() as i32 && py < img.height() as i32 {
                    img.put_pixel(px as u32, py as u32, color);
                //}
            }
        }
    }
}

#[allow(dead_code)]
struct Transform {
    scale: Point,
    c: Point,
    width: u32,
    height: u32,
}


impl Transform {
    fn new(mesh: &Mesh, width: u32, height: u32) -> Self {
        let (min, max) = min_max_coord(&mesh.pts);
        let size = Point::new(max.x - min.x, max.y - min.y);
        Self {
            scale: Point::new(width as f64 * 0.9 / size.x, height as f64 * 0.9 / size.y),
            c: Point::new((min.x + max.x) * 0.5, (min.y + max.y) * 0.5),
            width,
            height,
        }
    }

    fn point(&self, p: &Point) -> (i32, i32) {
        let x = (p.x - self.c.x) * self.scale.x + self.width as f64 * 0.5;
        let y = self.height as f64 * 0.5 - (p.y - self.c.y) * self.scale.y;
        (x.round() as i32, y.round() as i32)
    }
}
#[allow(dead_code)]
fn draw_mesh_frame(mesh: &Mesh, width: u32, height: u32, is_triangles: bool, is_nodes: bool, is_boundary: bool, is_front: bool) -> RgbImage {
    let mut img = ImageBuffer::from_pixel(width, height, Rgb([255, 255, 255]));
    if mesh.pts.is_empty() {
        return img;
    }
    let transform = Transform::new(mesh, width, height);
    // -----------------------------
    // Трикутники
    // -----------------------------
    if is_triangles {
        for triangle in &mesh.tris {
            let p0 = transform.point(&mesh.pts[triangle.0]);
            let p1 = transform.point(&mesh.pts[triangle.1]);
            let p2 = transform.point(&mesh.pts[triangle.2]);

            draw_line(&mut img, p0.0, p0.1, p1.0, p1.1, Rgb([0, 180, 0]));
            draw_line(&mut img, p1.0, p1.1, p2.0, p2.1, Rgb([0, 180, 0]));
            draw_line(&mut img, p2.0, p2.1, p0.0, p0.1, Rgb([0, 180, 0]));

            if is_nodes {
                draw_circle(&mut img, p0.0, p0.1,3, Rgb([0, 0, 255]));
                draw_circle(&mut img, p1.0, p1.1,3, Rgb([0, 0, 255]));
                draw_circle(&mut img, p2.0, p2.1,3, Rgb([0, 0, 255]));
            }
        }
    }
    // -----------------------------
    // Границя
    // -----------------------------
    if is_boundary {
        for segment in &mesh.bdry {
            let p0 = transform.point(&mesh.pts[segment.0]);
            let p1 = transform.point(&mesh.pts[segment.1]);
            draw_line(&mut img, p0.0, p0.1, p1.0, p1.1, Rgb([255, 0, 0]));

            if is_nodes {
                draw_circle(&mut img, p0.0, p0.1,3, Rgb([0, 0, 255]));
                draw_circle(&mut img, p1.0, p1.1,3, Rgb([0, 0, 255]));
            }
        }
    }
    // -----------------------------
    // Фронт
    // -----------------------------
    if is_front {
        for segment in &mesh.front {
            let p0 = transform.point(&mesh.pts[segment.0]);
            let p1 = transform.point(&mesh.pts[segment.1]);
            draw_line(&mut img, p0.0, p0.1, p1.0, p1.1, Rgb([0, 0, 0]));
        }
    }
    img
}

#[allow(dead_code)]
pub struct GifRecorder {
    encoder: Encoder<fs::File>,
    width: u16,
    height: u16,
    delay: u16,
}


impl GifRecorder {
    #[allow(dead_code)]
    pub fn new(filename: &str, width: u32, height: u32, delay: u16) -> Self {
        let file = fs::File::create(filename).expect("Cannot create GIF file");
        let encoder = Encoder::new(file, width as u16, height as u16,&[])
            .expect("Cannot create GIF encoder");
        let mut recorder = Self {encoder, width: width as u16, height: height as u16, delay};
        // У gif crate це робиться через set_repeat.
        recorder.encoder.set_repeat(Repeat::Infinite).expect("Cannot set GIF repeat");
        recorder
    }

    #[allow(dead_code)]
    pub fn add_frame(&mut self, mesh: &Mesh, is_triangles: bool, is_nodes: bool, is_boundary: bool, is_front: bool) {
        let img = draw_mesh_frame(mesh, self.width as u32, self.height as u32, is_triangles, is_nodes, is_boundary, is_front);
        let pixels = img.into_raw();
        let mut frame = Frame::from_rgb(self.width, self.height, &pixels);
        frame.delay = self.delay;
        self.encoder.write_frame(&frame).expect("Cannot write GIF frame");
    }
}
