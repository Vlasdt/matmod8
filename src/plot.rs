use plotly::common::Title;
use plotly::layout::{Axis, Layout};
use plotly::{Plot, Surface};

pub fn visualize_surface_plotly(u: &Vec<Vec<f64>>, x: &Vec<f64>, y: &Vec<f64>, name: &str) {
    let mut plot = Plot::new();
    let surface = Surface::new(u.clone()).x(x.clone()).y(y.clone());
    plot.add_trace(surface);
    let layout = Layout::new()
        .title(Title::from(format!("u(x, y) – {}", name)))
        .x_axis(Axis::new().title("x"))
        .y_axis(Axis::new().title("y"))
        .z_axis(Axis::new().title("u"));
    plot.set_layout(layout);
    plot.write_html(name);
}

