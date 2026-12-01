# kromast

Terminal Sanger chromatogram viewer. A prototype of [SqTr](../SqTr) in the same shape as [kembar](../kembar): a Rust library, a `clap` command, and a `ratatui` screen when stdout is a terminal.

```
 kromast  mini.ab1                                         12/48  C  Q40   Q20 92%  Q30 75%
┌ trace · 16 bases  A C G T ──────────────────────────────────────────────────────────────┐
│          /\      /\      /\                                                              │
│         /  \    /  \    /  \                                                             │
│  ______/    \__/    \__/    \______                                                      │
│  ▆  ▆  ▆  ▆  ▅  ▅                                                                          │
│  A  C  G  T  A  C                                                                          │
├ sequence · 48 bp ────────────────────────────────────────────────────────────────────────┤
│  ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT                                        │
└──────────────────────────────────────────────────────────────────────────────────────────┘
 left/right base   [ ] page   +/- zoom   g/G ends   ? help   q quit
```

The trace is a braille plot, kept short so a peak reads as a hill. Two files stack as a forward lane and a reverse lane. The reverse read is aligned as sequenced and as its reverse complement; the better score is the contig, and each disagreement takes the higher quality value. The consensus pane is where that call is edited. `w` writes a FASTA file of that result. The Mac app stays in SqTr.

## Build

The same build runs on Linux, macOS, and Windows. Rust 1.88 or newer is enough.

```sh
cargo build --release
```

Linux and macOS: `./target/release/kromast --help`

Windows: `target\release\kromast.exe --help`

Link it next to kembar if you want it on `PATH`:

```sh
ln -sf "$PWD/target/release/kromast" ~/.cargo/bin/kromast
```

## Use

```sh
kromast                                    # menu: one trace, or a pair
kromast sample.ab1                         # one trace
kromast forward.ab1 reverse.ab1            # both lanes, no contig yet
kromast sample.ab1 --report                # text summary, no TUI
kromast sample.ab1 --json                  # machine-readable summary
```

`o` opens the same menu from a trace that is already on screen. Choose one trace, or a forward and reverse pair, then move through the directory. In a pair, space marks each file and enter opens both. The browser starts in the folder of the files you launched with.

Names ending in `F` and `R` (`63F`, `1387R`, `_1_F`, `_2_R`, `M13F`, `M13R`) are ordered forward on top and reverse below, whichever file you list first. A pair builds a contig immediately. The reverse chromatogram is flipped when the reverse complement aligns better, and the cursor drives both traces. `f` and `r` write that read's base into the consensus; `e` then `a`/`c`/`g`/`t`/`n` types one; `x` deletes; `u` restores the previous consensus edit; `m` jumps to the next mismatch. `w` writes a FASTA file in the same folder. A single trace writes that read. A pair asks for a consensus file name, then writes the edited consensus. The same menu can also write the forward or reverse read.

Piped output skips the TUI and prints the text summary. `fixtures/mini.ab1` is a synthetic trace, regenerated with:

```sh
cargo test export_fixture -- --ignored
```

| Key | Action |
| --- | --- |
| `o` | open one trace, or a forward and reverse pair |
| `w` | write FASTA: the trace, or the consensus for a pair |
| `left` `right` `h` `l` | previous / next consensus base |
| `f` `r` | write the forward or reverse base into the consensus |
| `e` then `a` `c` `g` `t` `n` | type a consensus base |
| `n` | set the consensus base to N |
| `x` `delete` | delete the consensus base |
| `u` `ctrl-z` | undo the last consensus edit |
| `m` `M` | next / previous mismatch |
| `tab` | switch between the two lanes |
| `home` `end` `g` `G` | first / last base |
| `pgup` `pgdn` `[` `]` | page by half the window |
| `+` `-` | zoom in / out |
| `?` | help |
| `q` `esc` `ctrl-c` | quit |

The header shows the base number, the called base, its quality, and the Q20 / Q30 fraction for the whole read. Letters sit on the instrument peak, not on an even grid. A real trace opens on the first A/C/G/T at Q20 or better; `g` jumps back to the start.

## What the reader keeps from SqTr

- `DATA9`–`DATA12` when those four channels have the same length
- otherwise the largest 4-channel `DATA` set, then `DATA1`–`DATA4`
- `FWO_1` for channel order, with positional A/C/G/T when it is missing or unusable
- `PBAS2` before `PBAS1`, and the same preference for `PCON` and `PLOC`
