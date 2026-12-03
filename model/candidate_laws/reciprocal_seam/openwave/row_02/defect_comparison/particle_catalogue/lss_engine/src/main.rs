#[allow(dead_code)]
mod engine;
mod ensemble;

use engine::{Engine, EVENTS, PROTOCOLS};
use ensemble::Ensemble;
use std::{
    env, fs,
    io::{self, Write},
    process::ExitCode,
};

const HELP: &str = "lss --board l13|l202 --protocol travel|park|sustain|split|fuse|decay|gas|plasma
    [--steps N] [--holds N] [--region-offset native_offset] [--radius N]
    [--seed U32] [--pairs N] [--fixture path]

Writes one JSON observer snapshot per model step (including step zero).
The parity sector uses patch-cut readers. The ensemble sector advances seeded
directed-edge proposals on a reflecting graph. Steps, sweeps and energies are
dimensionless comparison settings. Both archived patches are embedded in the binary.";

struct Options {
    board: String,
    protocol: String,
    radius: usize,
    holds: usize,
    pairs: usize,
    seed: u32,
    steps: Option<usize>,
    center: Option<u64>,
    fixture: Option<String>,
}

fn options() -> Result<Options, String> {
    let mut config = Options {
        board: "l13".into(),
        protocol: "travel".into(),
        radius: 1,
        holds: 4,
        pairs: 8,
        seed: 1,
        steps: None,
        center: None,
        fixture: None,
    };
    let mut args = env::args().skip(1);
    while let Some(arg) = args.next() {
        let value = args
            .next()
            .ok_or_else(|| format!("missing value for {arg}"))?;
        let bad = || format!("invalid value for {arg}");
        match arg.as_str() {
            "--board" => config.board = value,
            "--protocol" => config.protocol = value,
            "--steps" => config.steps = Some(value.parse().map_err(|_| bad())?),
            "--holds" => config.holds = value.parse().map_err(|_| bad())?,
            "--pairs" => config.pairs = value.parse().map_err(|_| bad())?,
            "--radius" => config.radius = value.parse().map_err(|_| bad())?,
            "--seed" => config.seed = value.parse().map_err(|_| bad())?,
            "--region-offset" => config.center = Some(value.parse().map_err(|_| bad())?),
            "--fixture" => config.fixture = Some(value),
            _ => return Err(format!("unknown option {arg}")),
        }
    }
    if !["l13", "l202"].contains(&config.board.as_str()) {
        return Err("unknown board".into());
    }
    if config.steps.unwrap_or(0) > 1_000_000 {
        return Err("maximum --steps is 1,000,000".into());
    }
    Ok(config)
}

struct Fixture {
    graph: Engine,
    offsets: Vec<u64>,
    center: usize,
    digest: String,
}
fn fixture(data: &str, board: &str) -> Result<Fixture, String> {
    let mut offsets = Vec::new();
    let mut graph = None;
    let mut center = None;
    let mut digest = None;
    let mut name = None;
    for line in data.lines() {
        let parts = line.split_whitespace().collect::<Vec<_>>();
        let integer = |s: &str| {
            s.parse::<usize>()
                .map_err(|_| "invalid patch node index".to_string())
        };
        match parts.as_slice() {
            ["board", v] => name = Some(*v),
            ["center", v] => center = Some(integer(v)?),
            ["digest", v] if v.len() == 64 && v.bytes().all(|c| c.is_ascii_hexdigit()) => {
                digest = Some(v.to_string())
            }
            ["nodes", ids @ ..] if graph.is_none() => {
                offsets = ids
                    .iter()
                    .map(|s| s.parse::<u64>())
                    .collect::<Result<Vec<_>, _>>()
                    .map_err(|_| "invalid native offset")?;
                let mut unique = offsets.clone();
                unique.sort();
                unique.dedup();
                if offsets.len() != unique.len() {
                    return Err("duplicate native offsets".into());
                }
                graph = Some(Engine::new(offsets.len())?);
            }
            ["edge", a, b] => {
                graph
                    .as_mut()
                    .ok_or("missing nodes")?
                    .add_edge(integer(a)?, integer(b)?)?;
            }
            ["path", v @ ..] => {
                let g = graph.as_mut().ok_or("missing nodes")?;
                for s in v {
                    g.path_push(integer(s)?)?;
                }
            }
            _ => return Err("unrecognized patch record".into()),
        }
    }
    let center = center.ok_or("missing center")?;
    if center >= offsets.len() || name != Some(board) {
        return Err("wrong board or center offset".into());
    }
    Ok(Fixture {
        graph: graph.ok_or("missing nodes")?,
        offsets,
        center,
        digest: digest.ok_or("missing source digest")?,
    })
}

fn join_offsets(stations: impl Iterator<Item = u64>) -> String {
    stations
        .map(|k| k.to_string())
        .collect::<Vec<_>>()
        .join(",")
}
fn parity(out: &mut impl Write, p: &mut Fixture, c: &Options) -> Result<(), String> {
    let mode = PROTOCOLS
        .iter()
        .position(|&m| m == c.protocol)
        .ok_or("unknown protocol")?;
    let e = &mut p.graph;
    let limit = e.select_protocol(mode, c.holds)?;
    let survey = if let Some(target) = c.center {
        p.offsets
            .iter()
            .position(|&o| o == target)
            .ok_or("region center outside patch")?
    } else {
        p.center
    };
    let mut complete = true;
    for (node, d) in e.distances(survey)?.into_iter().enumerate() {
        if d <= c.radius {
            complete &= e.degree(node) == Some(3);
            e.region_set(node, true)?;
        }
    }
    for tick in 0..=c.steps.unwrap_or(limit).min(limit) {
        if tick > 0 {
            e.step().ok_or("incomplete schedule")?;
        }
        let members = join_offsets(
            p.offsets
                .iter()
                .enumerate()
                .filter(|(i, _)| e.q(*i) == Some(true))
                .map(|(_, o)| *o),
        );
        let edge = match e.event_edge().and_then(|id| e.edge_nodes(id)) {
            Some((a, b)) => format!("[{},{}]", p.offsets[a], p.offsets[b]),
            None => "null".into(),
        };
        let active = e
            .edges()
            .iter()
            .enumerate()
            .filter(|(i, _)| e.active(*i) == Some(true))
            .map(|(_, &(a, b))| format!("[{},{}]", p.offsets[a], p.offsets[b]))
            .collect::<Vec<_>>()
            .join(",");
        writeln!(out,concat!("{{\"sector\":\"z2-comparison\",\"board\":\"{}\",\"patch_sha256\":\"{}\",",
                "\"protocol\":\"{}\",\"step\":{},\"event\":\"{}\",\"flipped_edge\":{},\"flip_count\":{},",
                "\"odd_offsets\":[{}],\"active_edges\":[{}],\"region_offset\":{},\"radius\":{},",
                "\"all_incident_native_ports\":{},\"cut_count\":{},\"cut_parity\":{},",
                "\"enclosed_count\":{},\"enclosed_parity\":{}}}"),
            c.board,p.digest,c.protocol,e.step_no(),EVENTS[e.event_kind() as usize],edge,e.flip_count(),
            members,active,p.offsets[survey],c.radius,complete,e.cut_count(),e.cut_count()%2,
            e.enclosed_count(),e.enclosed_count()%2).map_err(|x|x.to_string())?;
    }
    Ok(())
}
fn ensemble_run(out: &mut impl Write, p: &Fixture, c: &Options) -> Result<(), String> {
    let mut run = Ensemble::new(
        &p.graph,
        usize::from(c.protocol == "plasma"),
        c.seed,
        c.pairs,
    )?;
    for tick in 0..=c.steps.unwrap_or(10) {
        if tick > 0 {
            run.step();
        }
        let cells = run
            .cells
            .iter()
            .enumerate()
            .filter(|(_, v)| **v != 0)
            .map(|(i, v)| format!("[{},{}]", p.offsets[i], v))
            .collect::<Vec<_>>()
            .join(",");
        let fields = run
            .potential
            .iter()
            .map(f64::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let order = join_offsets(p.offsets.iter().copied());
        let from = run
            .last_from
            .map(|i| p.offsets[i].to_string())
            .unwrap_or_else(|| "null".into());
        let to = run
            .last_to
            .map(|i| p.offsets[i].to_string())
            .unwrap_or_else(|| "null".into());
        writeln!(out,concat!("{{\"sector\":\"ensemble-comparison\",\"board\":\"{}\",\"patch_sha256\":\"{}\",",
             "\"protocol\":\"{}\",\"seed\":{},\"pairs\":{},\"sweep\":{},\"carriers\":{},\"net_charge\":{},",
             "\"occupied\":[{}],\"potential_order\":[{}],\"potential\":[{}],\"energy\":{},\"residual\":{},",
             "\"attempts\":{},\"accepted\":{},\"blocked\":{},\"idle\":{},\"rejected\":{},",
             "\"last_from\":{},\"last_to\":{},\"last_status\":{}}}"),
            c.board,p.digest,c.protocol,c.seed,run.pairs,run.sweep,run.count(),run.net_charge(),cells,order,
            fields,run.energy(),run.residual(),run.attempts,run.accepted,run.blocked,run.idle,run.rejected,
            from,to,run.last_status).map_err(|x|x.to_string())?;
    }
    Ok(())
}
fn execute() -> Result<(), String> {
    if env::args().skip(1).any(|a| a == "--help" || a == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let c = options()?;
    let raw = match &c.fixture {
        Some(file) => fs::read_to_string(file).map_err(|x| x.to_string())?,
        None => {
            if c.board == "l13" {
                include_str!("../fixtures/l13.patch").to_string()
            } else {
                include_str!("../fixtures/l202.patch").to_string()
            }
        }
    };
    let mut p = fixture(&raw, &c.board)?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    if matches!(c.protocol.as_str(), "gas" | "plasma") {
        ensemble_run(&mut out, &p, &c)?;
    } else {
        parity(&mut out, &mut p, &c)?;
    }
    out.flush().map_err(|x| x.to_string())
}
fn main() -> ExitCode {
    match execute() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("lss: {e}");
            ExitCode::FAILURE
        }
    }
}
