# sanger_screen

Screen Sanger sequencing reads against an Ensembl reference to genotype
CRISPR (clustered regularly interspaced short palindromic repeats) clones:
heterozygous and homozygous knock-ins, frameshift knock-outs, donor markers
and off-target changes, without opening a single `.ab1` file by hand.

Runs on your own computer. The only step that needs an internet connection is
fetching the gene reference from Ensembl the first time you screen a new
target; everything after that works offline, including repeat screens of the
same target.

---

## Install the app (nothing else needed)

Go to the **Releases** page of this repository and download the file for your
computer. Unzip it and double-click. Python travels inside the app, so there
is nothing to install and no terminal involved.

| your computer | file |
|---|---|
| Windows 11 | `SangerScreen-Windows.zip` |
| Mac with Apple Silicon (M1/M2/M3/M4) | `SangerScreen-macOS-AppleSilicon.zip` |
| Older Intel Mac | `SangerScreen-macOS-Intel.zip` |

The app is not signed with a paid certificate, so the first launch needs one
extra click:

- **Windows**: "Windows protected your PC" → **More info** → **Run anyway**.
  Some antivirus tools also quarantine freshly built apps of this kind; if
  that happens, restore it from quarantine or use the Quick start below.
- **macOS**: **right-click** the app → **Open** → **Open**. A plain
  double-click is refused the first time. If macOS says the app is damaged,
  open Terminal and run
  `xattr -dr com.apple.quarantine /Applications/SangerScreen.app`.

A small window appears saying the tool is running, and your browser opens on
it. Press **Quit** in that window when you are done.

### Building the apps

Maintainers do not build these by hand. Push a version tag and GitHub builds
all three on its own Windows and macOS machines, runs the genotype tests
against each build, and publishes a Release:

```
git tag v1.0.0
git push origin v1.0.0
```

The workflow is `.github/workflows/build-apps.yml`, and it can also be started
by hand from the **Actions** tab.

---

## Quick start without the app — no bioinformatics needed

**Windows 11**

1. Install Python once, from <https://www.python.org/downloads/>.
   In the installer, tick **"Add python.exe to PATH"** before clicking Install.
2. Download this repository: green **Code** button → **Download ZIP**, then
   right-click the ZIP → **Extract All**.
3. Open the extracted folder and double-click **`run_windows.bat`**.
   Windows may show "Windows protected your PC" → **More info** → **Run anyway**.

**macOS**

1. Install Python once, from <https://www.python.org/downloads/>.
2. Download this repository: green **Code** button → **Download ZIP**, then
   double-click the ZIP to unpack it.
3. Open the folder, **right-click** `run_mac.command` → **Open** → **Open**.
   (Right-click the first time only; macOS blocks double-clicked scripts
   downloaded from the internet. Afterwards a double-click works.)

   If macOS refuses to open it at all, open Terminal, type `bash ` (with the
   space), drag `run_mac.command` into the Terminal window, and press Return.
   That always works and does exactly the same thing.

Either way a black window appears, sets itself up on the first run — about a
minute, internet needed — and then your browser opens on the tool. Leave the
black window open while you work; closing it stops the tool.

Then: type the gene symbol and the amino-acid number you expect to change,
drag your `.ab1` files onto the page, and press **Screen clones**.

If no browser window opens, the black window prints an address like
`http://127.0.0.1:8711` — copy it into your browser.

---

## Install (for the command line)

The launchers above do this for you. To use the command line directly:

```
pip install --progress-bar on -r requirements.txt
```

Flask is only needed for the upload page; the command line needs biopython
alone. Ensembl is queried with the Python standard library.

## The upload page (closest to the CRISP-ID workflow)

```
python 20261202_sanger_screen_web.py
```

Open the printed address (`http://127.0.0.1:8711`). Type a gene symbol and
exon number, drag a whole plate of `.ab1` files onto the drop zone, press
**Screen clones**. The results table lists one row per clone, sorted
heterozygous knock-in first, then homozygous, then indels, then everything
else; **show only clones that differ** is ticked by default, so wild-type
clones are counted in the console log but kept out of the table. Each row
expands to the per-difference detail, and one button downloads both tables,
the Hypertext Markup Language (HTML) report and the reference FASTA as a zip.

You can paste a reference sequence instead of naming a gene, which is useful
for a knock-in locus where your donor differs from the genome. The server
binds to localhost only, uploads go to a temporary directory that is deleted
when the request finishes, and the single outbound request is the Ensembl
lookup.

## Step 1 — reference from a gene symbol

Three ways to say where to look, one of them required:

```
# by the residue you expect to change  (best for knock-in screening)
python 20261202_sanger_screen.py fetch-ref --gene SLFN14 --aa 219 --aa-ref K

# by exon number
python 20261202_sanger_screen.py fetch-ref --gene SLFN14 --exon 4

# by intron number
python 20261202_sanger_screen.py fetch-ref --gene SLFN14 --intron 3
```

`--aa 219` maps residue 219 through the transcript's protein to its codon,
finds the exon holding that codon, and fetches that exon with flanks — so you
never have to look up an exon number. The codon position is written into the
reference header, which is what lets the screen report changes as
`p.K219N (AAG>AAC)` rather than as a nucleotide position. `--aa-ref K` is
optional and worth giving: it fails loudly if residue 219 of the chosen
transcript is not K, which is the usual symptom of residue numbering that
belongs to a different isoform.

With a residue-based reference you can also write the expected edit the way
you think about it:

```
--expect p.K219N
```

### Speed

Both Ensembl responses (the gene lookup and the sequence) are cached under
`~/.cache/sanger_screen`, so the first screen of a given target pays the
network round trip and every later one makes **no network call at all**. A
cached run of five clones finishes end to end in about 0.35 s; alignment
itself costs roughly 9 ms per clone, so the number of clones is not what makes
a run slow — only an uncached Ensembl call is. `--no-cache` forces a refetch
(after an Ensembl release, say), and `--cache-dir` moves the cache.

## Step 1b — what the reference looks like

```
python 20261202_sanger_screen.py fetch-ref --gene SLFN14 --exon 4 --flank 300
```

Writes `20261202_SLFN14_exon4_ref.fa` (exon plus 300 nucleotides of flanking
intron on each side) and `20261202_SLFN14_exon4_fragments.fa` (the same
sequence tiled into 350 nucleotide fragments with 50 nucleotide overlap, for
primer design or one read per fragment).

The exon coordinates are stored in the FASTA header, so step 2 knows which
differences fall inside coding sequence:

```
>SLFN14_exon4 ENSG00000236682|ENST00000433516|chr17:33...|exon=301-466|flank=300
```

- Residue numbering is per transcript, so `--aa` and `--aa-ref` are only as
  right as the transcript: override with `--transcript ENST...` when your
  variant was called on a specific isoform.
- Default transcript is the Ensembl canonical one; override with
  `--transcript ENST00000433516`. **Exon numbering is per transcript** — check
  the genomic coordinates the command prints against your design.
- Minus-strand genes are returned in transcript orientation, so the reference
  reads 5'→3' the way your primers do.
- You can skip this step entirely and pass your own FASTA to `screen`
  (add `exon=<from>-<to>` to the header if you want the exon annotation).

## Step 2 — screen the reads

```
python 20261202_sanger_screen.py screen \
    --ref 20261202_SLFN14_exon4_ref.fa \
    --sanger ./sanger_run_2026-12-02/ \
    --expect exon+60A>G \
    --outdir results
```

Add `--only-different` to get the same filtered view as the web page.

`--sanger` takes directories, individual files or globs, mixing `.ab1`,
`.seq`, `.fasta` and plain base-only text files. Reverse reads are detected
and reverse-complemented automatically.

`--expect` is optional and takes either a protein change (`p.K219N`, only
with an `--aa` reference) or reference coordinates — `360A>G` for a position
in the reference FASTA, `exon+60A>G` for a position within the exon. Leave it
out when making a knock-out: indels are reported either way, and an indel
running through the targeted codon is called out as such.

### Output

| file | contents |
|---|---|
| `YYYYMMDD_<ref>_screen.tsv` | one row per clone: call, changes, read length, orientation, coverage |
| `YYYYMMDD_<ref>_variants.tsv` | one row per difference: position, exonic yes/no, zygosity, second-peak ratio, Phred, read position |
| `YYYYMMDD_<ref>_report.html` | the same with colour-highlighted alignments (red substitution, amber heterozygous, green expected edit) |

Calls: `WT`, `HET_KNOCK-IN`, `HOM_KNOCK-IN` (optionally `+OTHER`), `INDEL`
(with frameshift versus in-frame, so knock-out candidates are obvious),
`OTHER_VARIANT`, `NO_ALIGNMENT`.

### Heterozygous clones

For `.ab1` input the tool reads the four trace channels at every base call and
computes the ratio of the second-highest to the highest peak. Above
`--het-ratio` (default 0.3) the position is called heterozygous and written in
International Union of Pure and Applied Chemistry (IUPAC) notation — `A>R`
for an A/G double peak. This catches heterozygous knock-ins the base caller
reported as wild type, which is the case manual inspection usually misses.
`.seq`/`.fasta` input has no trace, so everything there is called homozygous.

### Tuning

| option | default | purpose |
|---|---|---|
| `--min-qual` | 20 | minimum Phred for a substitution call |
| `--het-ratio` | 0.3 | second/first peak ratio calling heterozygosity; lower = more sensitive, more noise |
| `--edge` | 20 | bases ignored at each read end |
| `--trim-cutoff` | 0.01 | Mott trimming cutoff (≈Q20); `--no-trim` to disable |
| `--min-score` | 200 | alignment score below which a read is `NO_ALIGNMENT` |
| `--no-alignments` | off | smaller HTML, summary tables only |
| `--only-different` | off | leave wild-type clones out of the tables and report; they are still counted in the console summary |

## Donor markers (silent / PAM-blocking changes)

If your homology-directed repair (HDR) donor carries silent or
protospacer-adjacent motif (PAM) blocking changes, every correctly edited
clone shows them. Tell the screen about them and they count as evidence of
editing instead of being tallied as off-target differences:

```
# read them from the donor itself
python 20261202_sanger_screen.py screen --ref <ref.fa> --sanger ./clones/ \
    --expect p.K219N --donor 20261202_K219N_donor.fa

# or list them by hand
    --silent "exon+698A>G,exon+703T>A"
```

With `--donor`, every substitution the donor carries relative to the reference
becomes a marker; the intended edit is recognised as the edit rather than
double-counted. The difference this makes:

| | without | with |
|---|---|---|
| edit + markers | `HOM_KNOCK-IN+OTHER`, "2 further differences" | `HOM_KNOCK-IN`, "donor marker(s) 2/2" |
| markers, no edit | `OTHER_VARIANT` | `DONOR_NO_EDIT` |
| edit + markers + a real extra | `+OTHER`, 3 differences | `+OTHER`, 1 difference |

`DONOR_NO_EDIT` is worth its own verdict: the donor reached the locus but the
intended change did not, so the clone is not what you want however clean the
trace looks. Partial marker counts (`1/2`) are also informative — they suggest
a partial conversion tract rather than clean HDR.

## A clone with no signal at all

An edited clone can show nothing — no edit, no donor markers — for reasons
that have nothing to do with its genotype. The screen now separates those from
a real wild-type result instead of lumping them together:

| call | meaning |
|---|---|
| `WT` | the target **was read** and matches the reference |
| `TARGET_NOT_READ` | the codon lies outside this read; the clone has not been screened at all |
| `TARGET_PARTIAL` | some codon bases were read and some were not, so `WT` is not a safe conclusion |

Every row now reports the reference interval the read actually covered
(`ref_range_read`, e.g. `550-880`), not just the percentage, and a count of
donor markers that fell outside the read. A clone whose primer read a stretch
downstream of the codon used to appear as `WT` with a healthy-looking
coverage figure; it is now `TARGET_NOT_READ`, and `--only-different` never
hides it.

What remains, if the target *was* read cleanly and still shows nothing:

- **Allele dropout.** The polymerase chain reaction (PCR) amplified only the
  unedited allele, so a true heterozygote reads as wild type. This is common
  when the donor or an indel disturbs a primer site. It is the main reason a
  heterozygous clone can look clean, and no amount of trace analysis will
  reveal it — it needs primers outside the homology arms, or a second
  amplicon.
- **A second peak below `--het-ratio`** — see the section below.
- **The clone really is unedited**, the donor having reached neither allele.

## Why was a clone not called heterozygous?

```
python 20261202_sanger_screen.py inspect --ref <ref.fa> --sanger clone.ab1
```

`inspect` prints the raw trace evidence at the targeted codon (or at
`--pos 660-662`) with **no thresholds applied**, so a clone that came back
wild type can be explained rather than guessed at. The status column names the
reason:

| status | meaning |
|---|---|
| `ok` | position read cleanly; the call stands |
| `second_peak_0.22_below_het_ratio_0.3` | a real minor peak, rejected only by the threshold — rerun `screen` with `--het-ratio 0.2` |
| `trimmed_off(kept_1-200)` | quality collapsed before the codon; the read never reached it |
| `within_edge_margin(20)` | the codon sits in the ignored read end; lower `--edge` |
| `not_covered_by_read` | the primer read a different stretch |
| `phred_below_20` | base call too poor to trust |

A second peak between roughly 0.10 and the threshold is the common case, and
the one worth re-running. Below about 0.10 it is trace noise, not an allele.

## Validation

`make_test_data.py` builds a synthetic reference and eight clones — wild type,
homozygous edit (text and trace), heterozygous edit as a real double-peak
.ab1, 1 nucleotide and 3 nucleotide deletions, an off-target substitution, and
a reverse-orientation read. All eight are called correctly, and the Ensembl
coordinate arithmetic is tested on both strands.

## Known limits

- Single reads only; forward and reverse reads of one clone are reported as
  two rows rather than merged into a consensus.
- Mosaic clones below roughly 20–25% of the signal are not reliably detected
  by Sanger sequencing at all.
- Large deletions that remove a primer site show up as `NO_ALIGNMENT` or
  truncated coverage, not as a called deletion.
- Homozygous insertions longer than about 20 nucleotides degrade trace quality
  downstream; check those clones by eye.


## Repository layout

| file | what it is |
|---|---|
| `run_windows.bat`, `run_mac.command` | double-click launchers for people who have Python |
| `20261207_sanger_screen_app.py` | desktop entry point, the thing PyInstaller freezes |
| `sangerscreen.spec` | build recipe: one `.exe` on Windows, a `.app` bundle on macOS |
| `.github/workflows/build-apps.yml` | builds and publishes the apps on a version tag |
| `20261202_sanger_screen_web.py` | the upload page |
| `20261202_sanger_screen.py` | the engine and command line (`fetch-ref`, `screen`, `inspect`) |
| `make_test_data.py` | builds synthetic clones of known genotype |
| `tests/test_screen.py` | checks every synthetic clone gets the genotype it was built with |
| `requirements.txt` | the two dependencies |

## Privacy

Everything runs on your own machine. Uploaded traces go to a temporary folder
that is deleted when the screen finishes, and the server listens on
`127.0.0.1`, so it is not reachable from the network. The single outbound
request is the Ensembl lookup, which sends a gene symbol and nothing else.
