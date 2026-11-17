use std::io::IsTerminal;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::Parser;
use kromast::pair;
use kromast::summary::Summary;
use kromast::trace::read_path;
use kromast::tui;
use kromast::tui::Lane;

/// Terminal Sanger chromatogram viewer.
#[derive(Parser, Debug)]
#[command(name = "kromast", version, about, long_about = None)]
struct Cli {
    /// One AB1 trace, a forward and reverse pair, or nothing to open the menu.
    #[arg(num_args = 0..=2)]
    paths: Vec<PathBuf>,

    /// Print a JSON summary instead of opening the TUI.
    #[arg(long)]
    json: bool,

    /// Print a text summary instead of opening the TUI.
    #[arg(long)]
    report: bool,
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("kromast: {err}");
            ExitCode::from(1)
        }
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let cli = Cli::parse();
    if cli.paths.is_empty() {
        if cli.json || cli.report || !std::io::stdout().is_terminal() {
            return Err("give one or two AB1 files".into());
        }
        tui::run(Vec::new(), std::env::current_dir()?)?;
        return Ok(());
    }
    let mut traces = Vec::with_capacity(cli.paths.len());
    for path in &cli.paths {
        if !path.exists() {
            return Err(format!("no such file: {}", path.display()).into());
        }
        if path.is_dir() {
            return Err(format!("{} is a directory", path.display()).into());
        }
        traces.push(read_path(path)?);
    }
    let arranged = pair::arrange(traces);
    if cli.json || cli.report || !std::io::stdout().is_terminal() {
        let summaries: Vec<Summary> = arranged
            .iter()
            .map(|(_, trace)| Summary::from_trace(trace, &path_of(&cli.paths, &trace.file_name)))
            .collect();
        if cli.json {
            if summaries.len() == 1 {
                println!("{}", summaries[0].to_json());
            } else {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&summaries).unwrap_or_else(|_| "[]".into())
                );
            }
        } else {
            for summary in &summaries {
                print!("{}", summary.to_text());
                if summaries.len() > 1 {
                    println!();
                }
            }
        }
        return Ok(());
    }

    let lanes = arranged
        .into_iter()
        .map(|(label, trace)| Lane::new(label, trace))
        .collect();
    tui::run(lanes, directory_of(&cli.paths[0]))?;
    Ok(())
}

fn directory_of(path: &Path) -> PathBuf {
    match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => std::env::current_dir().unwrap_or_else(|_| PathBuf::from(".")),
    }
}

fn path_of(paths: &[PathBuf], file_name: &str) -> String {
    paths
        .iter()
        .find(|path| {
            path.file_name()
                .map(|name| name.to_string_lossy() == file_name)
                .unwrap_or(false)
        })
        .map(|path| path.display().to_string())
        .unwrap_or_else(|| file_name.to_string())
}
