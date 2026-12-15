use std::error::Error;
use crate::draw::draw_mesh;
use crate::mesh::{Mesh, Point};

mod mesh;
mod util;
mod draw;
mod boundary;

fn main() -> Result<(), Box<dyn Error>> {
    let h = 0.05; // 1.0;
    let mut mesh = Mesh::new(h, r_fun);
    //let step = (5, 5);
    let step = (60, 60);
//    let step = (200, 200);
    let left_bot = Point::new(-4.5, -4.5);
    let right_top = Point::new(4.5, 4.5);

    mesh.create_boundary(left_bot, right_top, step);
    mesh.optimize_boundary(0.05);
    mesh.create_mesh()?;
    mesh.create_neighbours()?;

    draw_mesh(&mesh, 800, 800, "mesh.svg")?;
    Ok(())
}

fn circle(p: Point, p0: Point, radius: f64) -> f64 {
    radius.powi(2) - (p.x - p0.x).powi(2) - (p.y - p0.y).powi(2)
}
#[allow(dead_code)]
fn f_and(f1: f64, f2: f64) -> f64 {
    f1 + f2 - (f1 * f1 + f2 * f2).sqrt()
}
#[allow(dead_code)]
fn f_or(f1: f64, f2: f64) -> f64 {
    f1 + f2 + (f1 * f1 + f2 * f2).sqrt()
}
#[allow(dead_code)]
fn f_not(f1: f64) -> f64 {
    -f1
}

// Полумесяц
#[allow(dead_code)]
pub fn half_moon(p: Point) -> f64 {
    fn fun1(p: Point) -> f64 {
        circle(p, Point::new(0.0, 0.0), 2.0)
    }
    fn fun2(p: Point) -> f64 {
        circle(p, Point::new(2.0, 0.0), 1.0)
    }
    f_and(fun1(p), f_not(fun2(p)))
}

// Круг с отверстием
#[allow(dead_code)]
fn ring(p: Point) -> f64 {
    fn fun1(p: Point) -> f64 {
        circle(p, Point::new(0.0, 0.0), 2.0)
    }
    fn fun2(p: Point) -> f64 {
        circle(p, Point::new(0.0, 0.0), 1.0)
    }
    f_and(fun1(p), f_not(fun2(p)))
    //fun1(p)
}

// Прямоугольник
#[allow(dead_code)]
fn square(p: Point) -> f64 {
    let a = 4.0;
    let b = 4.0;
    f_and(a * a / 4.0 - p.x * p.x, b * b / 4.0 - p.y * p.y)
}

// Цветок
#[allow(dead_code)]
fn flower(p: Point) -> f64 {
    1.0 + 0.1 * (5.0 * p.y.atan2(p.x)).cos() - p.x.hypot(p.y)
}

// Окружности с отверстием
#[allow(dead_code)]
fn two_circles_with_hole(p: Point) -> f64 {
    let a = 1.0 - (p.x + 0.8) * (p.x + 0.8) - p.y * p.y;
    let b = 1.0 - (p.x - 0.8) * (p.x - 0.8) - p.y * p.y;
    a.max(b).min(p.x * p.x + p.y * p.y - 0.2 * 0.2)
}

// R-функция
fn r_fun(p: Point) -> f64 {
    half_moon(p)
    //square(p)
    //ring(p)
    //flower(p)
    //two_circles_with_hole(p)
}