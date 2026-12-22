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
        let contig = if arranged.len() == 2 {
            pair_report(&arranged)
        } else {
            None
        };
        if cli.json {
            if summaries.len() == 1 {
                println!("{}", summaries[0].to_json());
            } else {
                let payload = serde_json::json!({
                    "reads": summaries,
                    "contig": contig,
                });
                println!(
                    "{}",
                    serde_json::to_string_pretty(&payload).unwrap_or_else(|_| "{}".into())
                );
            }
        } else {
            for summary in &summaries {
                print!("{}", summary.to_text());
                if summaries.len() > 1 {
                    println!();
                }
            }
            if let Some(contig) = &contig {
                print!("{}", contig_text(contig));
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

fn pair_report(arranged: &[(String, kromast::trace::Trace)]) -> Option<serde_json::Value> {
    let forward = &arranged[0].1;
    let reverse = &arranged[1].1;
    match kromast::contig::build(forward, reverse) {
        Ok(mut built) => {
            if !pair::roles_certain(&forward.file_name, &reverse.file_name) {
                kromast::contig::flag_uncertain_roles(&mut built.contig);
            }
            let qc = &built.contig.qc;
            Some(serde_json::json!({
                "status": if qc.review_required { "review_required" } else { "ok" },
                "review_reason": qc.review_reason,
                "method": qc.method,
                "reverse_was_rc": built.contig.reverse_was_rc,
                "consensus": built.contig.sequence(),
                "overlap_ratio": qc.overlap_ratio,
                "overlap_length": qc.overlap_length,
                "overlap_identity": qc.overlap_identity,
                "dual_q20_columns": qc.dual_q20_columns,
                "dual_q20_conflicts": qc.dual_q20_conflicts,
                "dual_q30_columns": qc.dual_q30_columns,
                "dual_q30_conflicts": qc.dual_q30_conflicts,
                "internal_gaps": qc.internal_gaps,
                "orientation_margin": qc.orientation_margin,
            }))
        }
        Err(err) => Some(serde_json::json!({
            "status": "review_required",
            "review_reason": err,
        })),
    }
}

fn contig_text(contig: &serde_json::Value) -> String {
    let status = contig["status"].as_str().unwrap_or("review_required");
    let mut out = format!("contig {status}\n");
    if let Some(reason) = contig["review_reason"].as_str() {
        out.push_str(reason);
        out.push('\n');
    }
    if let Some(method) = contig["method"].as_str() {
        let identity = contig["overlap_identity"].as_f64().unwrap_or(0.0) * 100.0;
        out.push_str(&format!(
            "{} · overlap {} bp · identity {:.1}% · dual-Q20 conflicts {}/{}\n",
            method,
            contig["overlap_length"].as_u64().unwrap_or(0),
            identity,
            contig["dual_q20_conflicts"].as_u64().unwrap_or(0),
            contig["dual_q20_columns"].as_u64().unwrap_or(0),
        ));
    }
    if let Some(sequence) = contig["consensus"].as_str() {
        out.push_str(sequence);
        out.push('\n');
    }
    out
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
