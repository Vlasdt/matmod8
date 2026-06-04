use crate::plot::visualize_surface_plotly;

mod plot;

// Уменьшаем EPS, т.к. решение ~ h²
const EPS: f64 = 1e-8; // было 1e-4
const MAX_ITER: usize = 500_000; // было 200_000

// Точное решение (метод Ритца) – для сравнения, НЕ является точным решением уравнения
fn exact(x: f64, y: f64) -> f64 {
    let c = 35.0 / 208.0;
    c * (x * x - 1.0) * (y * y - 1.0) * (x + y)
}

// Правая часть уравнения Пуассона (из условия)
fn f(x: f64, y: f64) -> f64 {
    -x - y
}

// Граничные условия: u = 0 на всей границе
fn alpha(_x: f64) -> f64 {
    0.0
}
fn beta(_x: f64) -> f64 {
    0.0
}
fn gamma_0(_y: f64) -> f64 {
    0.0
}
fn gamma_1(_y: f64) -> f64 {
    0.0
}
fn alpha_xx(_x: f64) -> f64 {
    0.0
} // не используется, оставлено для совместимости

// Метод Якоби (адаптирован под область [-1,1])
fn solve_jacobi(M: usize, N: usize) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>, usize) {
    let hx = 2.0 / M as f64;
    let hy = 2.0 / N as f64;
    let x: Vec<f64> = (0..=M).map(|i| -1.0 + i as f64 * hx).collect();
    let y: Vec<f64> = (0..=N).map(|j| -1.0 + j as f64 * hy).collect();

    let mut u = vec![vec![0.0; N + 1]; M + 1];
    let mut u_new = vec![vec![0.0; N + 1]; M + 1];

    for i in 0..=M {
        u[i][0] = alpha(x[i]);
        u[i][N] = beta(x[i]);
    }
    for j in 0..=N {
        u[0][j] = gamma_0(y[j]);
        u[M][j] = gamma_1(y[j]);
    }

    let mut iter = 0;
    let mut max_diff = EPS + 1.0;

    while max_diff > EPS && iter < MAX_ITER {
        max_diff = 0.0;
        for i in 1..M {
            for j in 1..N {
                let val = (u[i - 1][j] + u[i + 1][j] + u[i][j - 1] + u[i][j + 1]) / 4.0
                    - hx * hy / 4.0 * f(x[i], y[j]);
                u_new[i][j] = val;
                let diff = (val - u[i][j]).abs();
                if diff > max_diff {
                    max_diff = diff;
                }
            }
        }
        for i in 1..M {
            for j in 1..N {
                u[i][j] = u_new[i][j];
            }
        }
        iter += 1;
    }
    (u, x, y, iter)
}

// Метод Зейделя (аналогично)
fn solve_seidel(M: usize, N: usize) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>, usize) {
    let hx = 2.0 / M as f64;
    let hy = 2.0 / N as f64;
    let x: Vec<f64> = (0..=M).map(|i| -1.0 + i as f64 * hx).collect();
    let y: Vec<f64> = (0..=N).map(|j| -1.0 + j as f64 * hy).collect();

    let mut u = vec![vec![0.0; N + 1]; M + 1];

    for i in 0..=M {
        u[i][0] = alpha(x[i]);
        u[i][N] = beta(x[i]);
    }
    for j in 0..=N {
        u[0][j] = gamma_0(y[j]);
        u[M][j] = gamma_1(y[j]);
    }

    let mut iter = 0;
    let mut max_diff = EPS + 1.0;

    while max_diff > EPS && iter < MAX_ITER {
        max_diff = 0.0;
        for i in 1..M {
            for j in 1..N {
                let old = u[i][j];
                let new = (u[i - 1][j] + u[i + 1][j] + u[i][j - 1] + u[i][j + 1]) / 4.0
                    - hx * hy / 4.0 * f(x[i], y[j]);
                u[i][j] = new;
                let diff = (new - old).abs();
                if diff > max_diff {
                    max_diff = diff;
                }
            }
        }
        iter += 1;
    }
    (u, x, y, iter)
}

fn max_error(u: &Vec<Vec<f64>>, x: &[f64], y: &[f64]) -> f64 {
    let mut err = 0.0;
    for i in 0..x.len() {
        for j in 0..y.len() {
            let diff = (u[i][j] - exact(x[i], y[j])).abs();
            if diff > err {
                err = diff;
            }
        }
    }
    err
}

fn print_table(u: &Vec<Vec<f64>>, x: &[f64], y: &[f64], name: &str) {
    println!("\n=== {} (h = {:.3}) ===", name, x[1] - x[0]);
    print!("      y\\x |");
    for i in 0..x.len() {
        print!("{:8.3}", x[i]);
    }
    println!();
    println!("---------+{}", "-".repeat(11 * x.len()));
    for j in (0..y.len()).rev() {
        print!("y = {:.3} |", y[j]);
        for i in 0..x.len() {
            print!("{:8.5}", u[i][j]);
        }
        println!();
    }
}

fn main() {
    println!("=== Практическая работа №8, вариант 1 ===");
    println!("Уравнение: u_xx + u_yy = -x - y,  область [-1,1]×[-1,1]");
    println!("Граничные условия: u = 0 на всей границе");
    println!("Приближённое решение (Ритц): u(x,y) = 35/208·(x²-1)(y²-1)(x+y)\n");

    let steps = [0.1, 0.05, 0.02, 0.01];

    for &h in &steps {
        let M = (2.0 / h + 0.5) as usize;
        let N = M;
        println!("\n========================================");
        println!("Шаг h = {:.3}  (сетка {}×{})", h, M, N);
        println!("========================================");

        let (u_jac, x, y, iter_jac) = solve_jacobi(M, N);
        let err_jac = max_error(&u_jac, &x, &y);
        println!("\nМетод Якоби:");
        println!("  Число итераций = {}", iter_jac);
        println!(
            "  Максимальная ошибка (относительно приближения Ритца) = {:.2e}",
            err_jac
        );

        let (u_seid, x, y, iter_seid) = solve_seidel(M, N);
        let err_seid = max_error(&u_seid, &x, &y);
        println!("\nМетод Зейделя:");
        println!("  Число итераций = {}", iter_seid);
        println!("  Максимальная ошибка = {:.2e}", err_seid);

        if M <= 20 {
            print_table(&u_jac, &x, &y, "Метод Якоби");
            print_table(&u_seid, &x, &y, "Метод Зейделя");
        }

        // Визуализация численного решения и приближения Ритца
        let mut u_ritz = vec![vec![0.0; N + 1]; M + 1];
        for i in 0..=M {
            for j in 0..=N {
                u_ritz[i][j] = exact(x[i], y[j]);
            }
        }
        visualize_surface_plotly(&u_seid, &x, &y, "seidel.html");
        visualize_surface_plotly(&u_ritz, &x, &y, "ritz.html");
    }

    println!("\n=== Завершение ===");
}
