# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Upgrade notes
- **synth-nmr 0.14.0 or later is now required.** 0.14.0 is the first version whose NEF
  writers accept more than one chain, which the multi-chain fix below depends on.

### Fixed
- On Python 3.14, NumPy 2.3.2 or later is now required. Older versions do not support Python 3.14 and can silently overwrite arrays that are still in use, giving wrong results ([numpy/numpy#28681](https://github.com/numpy/numpy/issues/28681)).
- **NEF files describe every chain of a multi-chain structure.** The sequence handed to the
  NEF writers was built from `sorted(set(structure.res_id))`, which ignores the chain: two
  chains numbered 1-10 collapsed to ten residues, each name taken from whichever chain
  `structure[structure.res_id == i][0]` happened to return first. So `--gen-shifts` on a
  two-chain structure reported predicting shifts for all 20 residues and then wrote a file
  holding 10, all labelled chain A, and had the chains differed in sequence the residue names
  would have been wrong as well. Nothing warned, and the result is valid NEF that parses in
  pynmrstar and NEF-Pipelines, so the loss was invisible unless you counted the rows. One
  sequence is now collected per chain and passed to the writers as a mapping, which
  synth-nmr's side of the fix ([synth-nmr #49](https://github.com/elkins-lab/synth-nmr/issues/49))
  writes out in full. Verified against NEF-Pipelines 0.1.129: `nef chains list` now reports
  both chains, and each chain's rows carry its own residues. This needs the mapping support
  added in synth-nmr 0.14.0, which is now the minimum: an older synth-nmr types that argument as
  a string and would iterate the mapping's keys, writing two chains as the residues `ALA` and
  `UNK`. synth-pdb briefly detected that and fell back to one chain with a warning; raising the
  floor removed the need, so the detection is gone.
- **The `synth_nef_file` fixture wrote a sequence frame of nonsense for a three-letter
  sequence.** `write_nef_restraints` passed `structure.sequence`, which is the caller's own
  argument echoed back, so a dashed three-letter sequence was read one character at a time:
  `ALA-GLU-ALA-ALA-ALA`, five residues, was written as nineteen -- `ALA LEU ALA UNK GLY ...`.
  A one-letter sequence was unaffected, which is why this went unnoticed. The sequence is now
  read from the built structure instead of the argument, so both input forms and multiple
  chains give the same, correct answer, and an inter-chain restraint can no longer name a
  chain the file never declares.
- **The dataset command rejects meaningless numeric options.** `--num-samples`
  below 1 and `--train-ratio` outside the open interval (0, 1) — including `nan`
  and `inf` — now stop with a usage error instead of being accepted and producing
  an empty or misleading dataset.

## [2.8.0] - 2026-12-26

### Upgrade notes
- **Salt-bridge counts can fall.** `find_salt_bridges()` no longer treats the neutral
  histidine tautomers `HIE` and `HID` as basic, so a Glu/Asp contact with one of them is
  no longer reported as a salt bridge. `HIS` and `HIP` still count. The same correction
  applies to the inter-chain salt-bridge search in validation reports, so a structure
  containing neutral histidines may report fewer salt bridges than it did in 2.7.0.
- **Some command-line options now stop with a usage error** instead of being accepted.
  `--max-attempts`, `--best-of-N` and `--n-decoys` below 1, `--refine-clashes` below 0,
  and `--resolution`, `--q-max` and `--solvent-padding` at or below 0 are rejected.
  Scripts that passed `--best-of-N 0` and relied on it meaning 1 need to pass 1.
- **`BatchedGenerator` now raises `ValueError` for invalid residue codes.** An unknown
  one-letter code such as `X` used to become alanine, and an unknown three-letter code was
  dropped from the chain. Correct or remove such codes before calling it.

### Fixed
- **The pH titration viewer is an isolated iframe, and redraws reliably in Colab.** Three rounds
  of fixes on this one viewer all turned on how output reaches an `ipywidgets.Output`:
  `py3Dmol.view.update()` emits a script addressed to a global belonging to whichever output first
  drew the viewer, and `clear_output(wait=True)` defers its clear onto the next output, which in
  this callback was the viewer itself -- a flash of a structure and then an empty box, with the
  text after it surviving. The cell now holds no Output widget at all. `view.write_html()` returns
  a complete document carrying the 3Dmol loader and the coordinates, which goes into an
  `ipywidgets.HTML` value as an iframe `srcdoc`, so nothing depends on the parent page, on
  execution order, or on a script surviving a widget re-render. Assigning the value replaces the
  frame at once, leaving no window for a clear to race a draw, and discarding the old iframe
  releases its WebGL context instead of orphaning it as `show()` does. Because the markup is
  widget state rather than script-injected DOM, nbconvert saves it, so the documentation site may
  render this viewer for the first time.
- **A neutral histidine is no longer counted as half of a salt bridge.** `BASIC_RESIDUES` in
  `synth_pdb/biophysics.py` listed `HIE` and `HID` alongside `HIS` and `HIP`, directly under a
  comment reading "Specific atoms that carry the formal charges". `HIE` and `HID` are the neutral
  tautomers and carry none, so `find_salt_bridges` reported a Glu-His contact at every pH: measured
  on `ph_titration_lab`'s own peptide, the same bridge at 4.934A at pH 2 and at pH 10, unchanged by
  `apply_ph_titration`. That is the opposite of what the tutorial teaches, which is that the bridge
  appears only below the histidine pKa of about 6. `HIS` is kept, since in a PDB file it means the
  protonation is unspecified and it is conventionally treated as protonatable, and `HIP` is the
  explicitly +1 form. The duplicate list in `validator.py`'s inter-chain salt-bridge search, which
  its own comment says reuses this logic, is corrected to match.
- **The pH titration tutorial now demonstrates its own lesson.** Side-chain rotamers are drawn at
  random, and the Glu-His distance in this helix straddles the 5A cutoff -- measured between 4.2
  and 5.5A over ten unseeded runs, so the bridge appeared for about six readers in ten and the
  notebook silently showed nothing for the rest. The structure is now generated with `seed=0`,
  which gives one bridge at pH 5.5 and below and none at pH 6.0 and above.
- **Three tutorials no longer blank their 3D viewer when a control is used.** Measured in Colab on
  `ph_titration_lab`: dragging the pH slider gave a brief flash of the new structure and then an
  empty box, with no WebGL or loader errors in the console -- the viewer was drawn and then
  deleted. The cause is that `some_output.clear_output(wait=True)` and
  `IPython.display.clear_output(wait=True)` are not equivalent inside a `with some_output:` block:
  the function publishes a clear on the iopub channel, which the block captures in sequence with
  the display data after it, while the widget's own method acts out of band, so the deferred clear
  landed after the replacement had rendered and wiped it. `ph_titration_lab`,
  `protein_quality_assessment` and `virtual_nmr_spectrometer` all drew a viewer with `show()`
  inside a block cleared by the method; they now call the function, as `gfp_molecular_forge`
  already did. This was latent before the viewer moved inside the Output widget, where it only
  cleared printed text.
  Calling the function was necessary but not sufficient: with `wait=True` the clear is deferred
  until the next output arrives, and in these callbacks that next output is the viewer, so the
  clear destroyed what it was making room for -- measured in Colab as a brief flash of a
  structure and then an empty box, with the `print()` lines after it surviving. The four
  callbacks that draw a viewer first now clear immediately: `ph_titration_lab`,
  `protein_quality_assessment`, `virtual_nmr_spectrometer` and `folding_landscape`.
  `ph_titration_lab` also publishes its pH heading before the viewer, so the viewer is never
  the first output in the block.
- **The notebook checks now read the code as Python.** `tests/test_notebook_colab_hygiene.py`
  gains a test that every code cell parses, and one banning an Output widget's own
  `clear_output` method. The first was added after an edit left a comment block and a call at the
  wrong indentation in two notebooks: the regex tests still passed and
  `scripts/check_notebook_usability.py` still reported no errors, because neither parses the
  cells, and CI executes only 20 of the 47 notebooks.
- **`gfp_molecular_forge`'s slider now changes the picture.** Measured: `form_gfp_chromophore()`
  moves no atoms -- coordinates, atom count, atom names and elements come back identical, and the
  only change is the residue name `SER`/`TYR`/`GLY` to `CRO`. The notebook then styled the triad
  with one selector listing all four names, so the same 39 atoms were drawn the same way before and
  after, and every step of a four-step maturation slider rendered an identical structure under a
  banner describing a different chemical stage. The triad is now cyan before the rename and magenta
  after, so the one transformation the library performs is the one the reader can see, and the
  surrounding markdown says plainly that the geometry is not remodelled and that steps 2 to 4 share
  one structure.
- **The pH slider's 3D viewer now follows the slider in Colab.** `ph_titration_lab` was the
  one tutorial that reused a single viewer, re-drawing it with py3Dmol's `view.update()`. Measured
  in Colab: the structure rendered once and then never changed again, while the text below it went
  on reporting the new pH and salt-bridge count -- so dragging to pH 4 printed "Salt bridges
  detected: 1" and "Notice the yellow cylinders" above a pH 7.4 structure that had neither.
  `update()` emits only a bare `<script>` calling `render()` on a `viewer_<id>` global owned by the
  output that first drew the viewer, and the slider publishes its redraws into a different output
  area, so the call never lands. The callback now builds a fresh viewer and calls `show()`, which
  publishes a self-contained payload carrying the 3Dmol loader with it -- the pattern the other six
  slider tutorials already use, confirmed working in Colab. `continuous_update=False` keeps that to
  one viewer per release of the slider.
- **`gfp_molecular_forge`'s fluorescence label now appears.** The label was gated on
  `step == "4. Oxidation"`, but the maturation steps are `"3. Oxidation"` and `"4. Dehydration"`,
  so the branch was dead and the green "FLUORESCENT!" payoff never rendered at any step. It is now
  gated on the final step, which also survives a revision of the maturation order.
- **Two tutorials no longer upgrade Colab's own ipywidgets.** `nerf_geometry_lab` and
  `protein_quality_assessment` installed with `%pip install --upgrade … 'synth-pdb[physics]'
  py3Dmol biotite ipywidgets`. Colab pins ipywidgets to match its widget manager, and replacing it
  mid-session with no kernel restart to follow is what leaves "Error displaying widget: model not
  found" where the sliders should be -- in two tutorials whose sliders are the tutorial. The line
  is now two installs, so `--upgrade` still reaches synth-pdb, which is what it was for, and no
  longer reaches ipywidgets.
- **Three sliders rebuild their 3D viewer on release instead of at every step.** py3Dmol's
  `show()` says it "will orphan any previously instantiated viewer windows"; each orphan holds a
  WebGL context until the browser collects it, and a browser allows only so many at once, which is
  the "py3Dmol WebGL context exhaustion" the 1.39.0 notes record fixing in Colab. The sliders in
  `gfp_molecular_forge`, `latent_space_explorer` and `ph_titration_lab` had no
  `continuous_update=False`, so dragging spent one viewer per step passed over -- sixteen of them
  across `ph_titration_lab`'s pH 2 to 10. They now rebuild once, when the drag ends.
- **Six tutorials now show their graphics on the documentation site.** Measured against the
  published pages: five put their 3D viewer inside an `ipywidgets.Output` driven by a slider, and
  a page with no kernel behind it published a placeholder reading "Move the slider above to load
  the 3D structure" instead of a structure. py3Dmol emits a `<script>` that loads 3Dmol.js; inside
  an Output widget it is replayed from saved widget state rather than executed, so the viewer
  stayed on py3Dmol's own "3Dmol.js failed to load" message, which the placeholder was hiding.
  Each of those cells now also draws its first frame as an ordinary cell output, which survives
  nbconvert, while a live kernel still gets the interactive widget. `folding_landscape` and
  `latent_space_explorer` additionally set a Plotly renderer only inside their Colab branch, so the
  docs build had none and `fig.show()` published nothing at all -- the folding energy landscape and
  the latent space scatter were both absent. The alignment tensor sphere in
  `rdc_alignment_explorer` and the RDC bar chart in `virtual_nmr_spectrometer` travelled as
  `ipywidgets.Image` buffers, which nbconvert's embedded widget state does not carry, and published
  as empty boxes; both are now emitted as cell outputs too. Verified by executing all six with the
  docs workflow's own `nbconvert --execute` and `CI` blanked: across the six, 6 viewers, 3 Plotly
  figures and 13 matplotlib figures, where the published pages carry 1, 1 and 10. The static frames
  are drawn only off Colab, so a Colab session keeps the prompt and the working slider it has today
  and gains no frozen duplicate. `nerf_geometry_lab` still publishes no Plotly figure: it uses
  `display(fig)`, which emits Plotly's mimetype bundle, and nbconvert renders no such bundle
  whatever renderer is set.
- **The command line rejects numeric options that cannot mean anything.** `--max-attempts`, `--best-of-N` and `--n-decoys` below 1, `--refine-clashes` below 0, and `--resolution`, `--q-max` and `--solvent-padding` at or below 0 now stop with a usage error. Before, `--mode cryo-em --n-decoys 0` ended in a numpy traceback, `--resolution -1` wrote a map labelled "-1.0A resolution", `--n-decoys -2` reported "Generated -2 decoys", and `--best-of-N 0` was silently treated as 1.
- **Fifteen notebooks no longer tell readers things that are not so.** Three still said to "wait
  for the crash" and run every cell twice, though their setup cells stopped restarting the kernel;
  the burial lab labelled its bars from a fixed list, so a structure at 0.753 was marked "?" while
  its own colour said fail; the folding lab advertised simulated annealing but runs repeated
  minimization with no temperature schedule, and printed a hard-coded "v1.0"; the distance geometry
  lab promised magenta restraint cylinders from a drawing loop whose body was `pass`; the molecular
  machine lab promised NMR shifts it never computes and called a random-torsion linker a beta turn;
  and the latent space and fitness notebooks stated values ("~XX%", "0.917") that are computed at
  run time.
- **"Zero-copy" now reflects what was measured.** `torch.from_numpy` does share `synth-pdb`'s
  coordinate buffer, and that notebook says why. JAX and MLX both convert float64 to float32 and
  do not share memory, so those two notebooks no longer claim otherwise; the handover demo's
  `.float()` call breaks the sharing for PyTorch too.
- **Corrected the science in seven tutorial notebooks.** The Guinier curvature test was
  reversed (an upturn at low q means aggregation, a downturn means repulsion); GFP maturation
  attributed the Tyr66 Cα=Cβ bond to dehydration rather than oxidation, and listed the steps in
  an order that trapped-intermediate structures do not support; the CSI tutorial had upfield and
  downfield swapped; the formats lab announced a deprecation "as of 2027" that has not happened;
  Kjaergaard et al. was cited as PNAS 2013 instead of Protein Science 2010; F ≥ 0.70 was described
  as a BMRB and PDB deposition gate, which it is not; and a Cα–Cα restraint was called an NOE.
- **The defensibility dashboard's normalised chart now means what it says.** One criterion was
  inverted, so a good bond Z-score plotted as a failure, and three others were bounded above by
  1.0 and could never cross the pass line. Each criterion is now a margin against its own
  threshold, so 1.0 is the pass line for all five; the values agree with the notebook's own
  pass/fail grid.
- **Five notebooks no longer present a 76-residue helix as folded ubiquitin.** `conformation="alpha"`
  with ubiquitin's sequence gives an elongated rod, not the β-grasp fold, and the notebooks went on
  to discuss its hydrophobic core and flexible tail. Each now says what the model is, and the
  claims about real ubiquitin are marked as literature context rather than results.
- **Two notebooks no longer present a circular result as validation.** The RDC lab fitted the
  alignment tensor to the couplings it then scored and called a low Q-factor proof of the engine;
  the AlphaFold lab drew its pLDDT trace from the same labels used to build the chain and called
  the agreement a three-way correlation.
- **Two tutorial notebooks install a release instead of the master branch.** The pH
  titration and virtual CD labs installed `git+https://github.com/elkins-lab/synth-pdb.git`,
  so a reader on Colab got unreleased code that need not match the documentation.
- **Six more tutorial notebooks install what they import on Colab.** The two SAXS labs
  and the GNN explorer needed `synth-pdb[saxs]` and `synth-pdb[gnn]`; the three
  framework handovers never installed synth-pdb at all, so they stopped at the first
  import.
- **`BatchedGenerator` rejects invalid residue codes** instead of building a shorter
  chain than the sequence asks for. `"ALA-GLY" * 2` leaves a `GLYALA` token, which was
  silently dropped; an unknown one-letter code silently became alanine. Both now raise
  `ValueError`, as `generate_pdb_content()` already did. The orientogram lab hit the
  first of these and built 29 residues where it said 32.
- **Nine tutorial notebooks now install OpenMM on Colab.** Without it, some stopped
  with an error and others showed wrong results. For example, the Ramachandran
  explorer called every pair of angles relaxed.
- **The Ramachandran explorer measures energy from an ideal helix.** With OpenMM
  installed, its fixed limits would have called every pair of angles a severe clash.
- **Three "Open in Colab" badges now link to the notebook itself** instead of a
  symlink to it.
- **BioPandas can open the mmCIF files.** They lacked `_entry.id`, which the mmCIF
  dictionary requires, so BioPandas stopped with `KeyError: 'entry'`. BinaryCIF files
  now have it too.

### Changed
- **`special_chemistry` documents what it does and does not do.** The module's maturation overview
  gave the order as cyclization, dehydration, oxidation; `gfp_molecular_forge` was corrected in
  #125 to put oxidation second, with the note that the order of the last two is debated and that
  trapped-intermediate structures favour oxidation first. The module now matches the tutorial and
  carries the same caveat. `form_gfp_chromophore`'s docstring no longer says it adjusts covalent
  connectivity "conceptually" -- it states that no atom is moved, added or removed, and that ring
  closure, the loss of water and the Ca-Cb desaturation are not performed.

## [2.7.0] - 2026-12-25

### Upgrade notes
- **Some seeded output changes.** The same seed and settings can give different
  files from 2.6.0 in these cases:
  - Structures that contain histidine have different ring hydrogens.
  - Random coils can take a different path.
- **Histidine is always named `HIS` in output files,** never `HIE`, `HID` or `HIP`.
- **Some NEF tag and saveframe names changed,** because the files now follow the NEF
  1.1 format. Relaxation tags start with `_synth_nmr_relaxation`.
- **synth-nmr 0.13.0 or later is now required.**
- **A `--format` that contradicts the `--output` extension is now an error.** For
  example, `--format pdb --output x.cif` used to write PDB text to `x.cif`. Drop
  `--format`, or change the file name.
- **Four D-residues have new names in output files.** D-Asn, D-Met, D-Phe and D-Ser
  are now written as `DSG`, `MED`, `DPN` and `DSN`, their codes in the PDB's
  Chemical Component Dictionary, instead of `DAN`, `DME`, `DPH` and `DSE`, which
  name other compounds. Files and sequences with the old codes are still read.
  This also removes false close contacts between bonded atoms of these residues
  from validation reports.

### Added
- **`--disulfides` names the cysteine pairs to bond.** During `--minimize`,
  pairs such as `--disulfides 6-20,14-31,33-42` get the bonding restraint
  whatever their starting distance, so the result no longer depends on the
  starting coil. The API takes the same pairs as
  `generate_pdb_content(..., disulfides=[(6, 20), (14, 31), (33, 42)])`.
  Without the option, pairs are still detected automatically by sulfur
  proximity, while `disulfides=[]` bonds nothing and suppresses that
  detection. The SSBOND records list exactly the named pairs that formed,
  and the numbering follows capped termini. Invalid pairs (not cysteines,
  out of range, a residue named twice) fail with a clear error before
  generation starts, and a named pair that does not form because
  minimization failed raises an error naming the pair instead of
  returning a structure with SSBOND records for a bond that never formed.
- **`SOURCE_DATE_EPOCH` sets the date in the PDB `HEADER` record,** so seeded files
  are identical on different days. An invalid value is ignored with a warning.

### Changed
- **Importing `synth_pdb` no longer imports its heavy dependencies.**
  The package `__init__` eagerly imported the generator, validator,
  physics and MSA modules, so any `import synth_pdb` -- including code
  that only wanted `synth_pdb.data` or `synth_pdb.pdb_utils` -- pulled
  in biotite, numpy, synth-nmr and OpenMM. The public names
  (`PeptideGenerator`, `PeptideResult`, `BatchedGenerator`,
  `PDBValidator`, `EnergyMinimizer`, `CoevolutionModel`,
  `MetropolisHastingsSampler`, `generate_msa`) are now resolved lazily
  on first access via PEP 562 `__getattr__`, cached on the package, and
  listed in `__all__`/`__dir__`; `TYPE_CHECKING` imports keep type
  checkers and IDEs seeing the same API. `from synth_pdb import
  PeptideGenerator` behaves as before, it just pays for the import only
  when the name is used. One visible difference: a missing or broken
  heavy dependency now surfaces when a public name is first accessed,
  not at `import synth_pdb` time.
- Tidied the repository root. `incubator/` moved to `examples/incubator/`, the
  experimental PDB files used by tests moved from `artifacts/benchmark_cache/` to
  `tests/data/experimental/`, and `publish.sh` moved to
  `scripts/check_release_build.sh`. The `setup.py` shim and the `requirements.txt`
  that only ran `pip install -e .[dev]` were removed; install with
  `pip install -e ".[dev]"`.

### Fixed
- **Histidine is now written as `HIS`, with the ring hydrogens that match `--ph`.**
  Files used the force-field names `HIE`, `HID` and `HIP`, which tools such as
  Biopython's `PPBuilder` skip, and minimized files listed these residues as `HETATM`.
  The hydrogens did not match the names either: minimized structures ignored `--ph`,
  and unminimized ones always had both. Now `HD1` and `HE2` are both present below
  pH 6.0 and only one is from pH 6.0 up. A histidine bound to zinc has its hydrogen on
  the nitrogen facing away. Scripts that look for the old names need updating, and
  seeded structures that contain histidine will differ from earlier versions.
- **Other NMR software can read the NEF files.** synth-pdb now requires synth-nmr
  0.13.0, whose files follow the NEF 1.1 format; before, parsers such as pynmrstar
  rejected them. Some tag and saveframe names changed, so scripts that look for the
  old names need updating. Relaxation tags now start with `_synth_nmr_relaxation`.
- **Biopython can read the PDB files.** Its default `PDBParser` stopped with
  `KeyError: '1; molecule'`, because the `COMPND` and `SOURCE` header records put
  several fields on one line. Each field now has its own numbered line, as the PDB
  format requires.
- A named disulfide pair that does not close during minimization no longer
  ends a `--guarantee-valid` or `--best-of-N` run on the first attempt: the
  attempt is excluded (with the pair and its final SG-SG distance logged)
  and the loop moves to the next seed, failing only if every attempt
  fails. The failure is now raised as `DisulfideNotFormedError` (a
  `RuntimeError`, carrying the pair and distance) so it can be told apart
  from `InvalidDisulfideError`, which still exits immediately because no
  seed can fix an invalid pair. (#75)
- **Random coils avoid the real carbonyl oxygen.** The check that keeps a coil
  from crossing itself predicted each O at a fixed N-CA-C-O dihedral of 180
  degrees instead of psi + 180, up to about 2 A from where it ends up. The same
  seed can give a different random coil from 2.6.0.
- **NMR, CD, coupling and MSA files no longer overwrite the structure.** With an
  `--output` name that does not end in `.pdb`, such as `x.cif`, options like
  `--gen-nef` and `--gen-couplings` wrote their file over the structure file. They
  now write `x.nef`, `x_j.csv` and so on, as they do for `x.pdb`.
- **`--format` now follows the `--output` extension** (#93). `--output x.cif` without
  `--format` writes mmCIF instead of PDB text in a `.cif` file (likewise `.bcif` and
  `.pdb`); with neither, the default stays `pdb`.

## [2.6.0] - 2026-12-22

### Upgrade notes
- **Some seeded output changes.** The same seed and settings can give
  different files from 2.5.0 in these cases:
  - Batched peptide structures contain one additional atom (`OXT`) per chain,
    in both backbone-only and full-atom modes. This also changes the atom
    count of ensembles returned by `PeptideGenerator.generate_ensemble()`.
  - A compact cluster of three or more cysteines yields fewer `SSBOND`
    records, because each cysteine now forms at most one disulfide.
  - Multi-chain structures generated with `cap_termini=True` get ACE and NME
    caps on every chain, not just chain A.
  - Distances and angles from `compute_6d_orientations` change for residues
    without a C-beta, such as glycine.
  - The bundled quality classifier was retrained, so quality scores can change
    for the same structure.
- **`synth_pdb.data.RAMACHANDRAN_POLYGONS` is gone.** Use
  `PDBValidator.get_ramachandran_statistics()` to classify phi/psi against the
  Top8000 contours.
- **`validate_all()` now checks `SSBOND` records,** so `--guarantee-valid` and
  `--best-of-N` can reject structures that 2.5.0 accepted.
- The web demo and the `gui` extra now need Streamlit 1.40 or later.

### Added
- **`PDBValidator.validate_disulfides()`** checks that `SSBOND` records describe
  disulfides a molecule could have. Cysteine's SG is divalent and one bond is
  already spent on CB, so the single free valence that remains allows one
  partner per cysteine and one bond per pair. A residue named in two records,
  the same pair named twice, or a residue bonded to itself is now a violation.
  The records are also cross-checked against the coordinates: naming a residue
  that is absent, is not a cysteine, or has no SG atom is a violation, as are
  sulfurs closer than 1.5 Å or further apart than 4.5 Å. A pair between 2.2 Å
  and 4.5 Å is reported as a warning rather than a violation, because
  generation annotates pairs that minimization is expected to close.
  `validate_disulfides()` runs as part of `validate_all()`, so
  `--guarantee-valid` and `--best-of-N` reject structures whose header claims a
  bond the coordinates contradict.
- **Shared disulfide thresholds** in `synth_pdb.data`: `SSBOND_MIN_SEPARATION`,
  `SSBOND_BONDED_MAX` and `SSBOND_ANNOTATION_MAX`. The generator previously
  hardcoded its capture window, so the writer and the checker could have
  drifted apart.
- **Rendered tutorial outputs on the documentation site.** The docs workflow
  now executes the 19 notebooks listed in `.github/rendered-notebooks.txt`
  before running mkdocs, so published tutorials show their figures, tables and
  3D viewers instead of bare source code. Execution happens in the workflow's
  own checkout and nothing is committed, because `gh-deploy` pushes only the
  built site. A notebook earns rendered output by being executed in
  `test_notebooks_colab.yml`; `tests/test_rendered_notebooks.py` enforces that
  coupling, along with the nav entries and `execute: false` that the
  arrangement depends on. Because the docs build runs with `CI` blank, to get
  Plotly figures rather than suppressed ones, `test_notebooks_colab.yml` also
  re-runs the rendered notebooks that branch on `CI` with it blank, so both
  paths are checked before a deploy takes one.

### Changed
- **The web demo was redesigned.** Its 3D view embedded the notebook viewer, with a
  banner, rows of buttons labelled `[GHOST]` and `[RESET]`, and a small molecule; on a
  phone the result appeared below every input. Settings now sit in a sidebar, the
  structure is built on page load and fills the page in a plain 3Dmol.js view with
  style and colour controls, and validation, NMR data and the reproduce command are
  tabs below it. The stress tests moved to the sidebar's **Start from** menu. The demo
  and the `gui` extra now need Streamlit 1.40 or later.

### Removed
- **`synth_pdb.data.RAMACHANDRAN_POLYGONS`** and the private
  `PDBValidator._is_point_in_polygon` helper. Nothing has used them since the
  quality filter moved to the Top8000 contours (#53); use
  `PDBValidator.get_ramachandran_statistics()` to classify phi/psi.

### Fixed
- **Quality-filter Ramachandran features used the old polygons** (#53). The
  validator has judged phi/psi against MolProbity's residue-specific Top8000
  contours since 2.4.0, but `extract_quality_features` still tested every
  residue against hand-drawn "General" polygons with no left-handed or bridge
  region, so the classifier saw ordinary glycine and left-handed residues as
  outliers. The features now come from `PDBValidator.get_ramachandran_statistics()`,
  the same contours and chain-break handling validation uses. The bundled
  classifier was retrained, so quality scores can change for the same
  structure.
- **29 Colab badges pointed at a branch that does not exist.** The badges
  embedded in the tutorial notebooks used `elkins/synth-pdb/blob/main`, and
  this repository has no `main` branch, so Colab had nothing to open. All 37
  notebook badges now use `elkins-lab/synth-pdb/blob/master`, matching the
  badges in `README.md` and the documentation, which were already correct —
  which is why a reader arriving from the docs site saw a working link while
  the same notebook's own badge failed. `tests/test_notebook_colab_hygiene.py`
  now checks every badge against the owner and branch `README.md` uses, and
  that the file it names is in the repository.
- **Nine tutorials killed their own kernel on Colab.** Their setup cells ended
  with `os.kill(os.getpid(), 9)` and a printed instruction to run everything
  again. SIGKILL is not a restart: Colab shows a crashed session and wipes the
  output, including the instruction, so no structure appeared until the reader
  worked out for themselves that the notebook had to be run twice. The kill is
  gone from all nine, and `virtual_nmr_spectrometer` no longer pins
  `numpy<2.0`, the downgrade the restart existed to force. That pin is obsolete:
  synth-pdb requires only `numpy>=1.26.4`, and the stack installs and runs on
  NumPy 2.x. Since Colab already ships NumPy 2.x, the pin was downgrading a
  working runtime under packages built against it.
  `tests/test_notebook_colab_hygiene.py` guards both, because the Colab branch
  is one no CI run executes.
- **Disulfide detection could claim several bonds from one cysteine.** Where
  three or more sulfurs sat within the capture window, every close pair was
  annotated, so a residue could appear in two or three `SSBOND` records. A
  cysteine has one SG atom and forms at most one disulfide, so those structures
  were chemically impossible. Pairs are now assigned shortest contact first,
  each sulfur used once, matching what the physics engine does when it perceives
  bonds for minimization. Structures with well-separated disulfides are
  unaffected; a compact cysteine cluster now yields fewer records.
- **Virtual C-beta position in 6D orientations.** `compute_6d_orientations` and
  `BatchedPeptide.get_6d_orientations` rebuilt a missing C-beta (glycine, or any
  residue without one) with the wrong chirality, about 2.45 Å from where it
  belongs. Distances and angles involving those residues change; residues with
  a real C-beta are unaffected.
- **Backbone-only input to `compute_6d_orientations`.** Any input with four atoms
  per residue was assumed to be N, CA, C, CB, so for N, CA, C, O coordinates the
  carbonyl O was used as the C-beta. Atoms are now always selected by name, and
  a missing C-beta is rebuilt.
- **`cap_termini=True` capped only the first chain of a multi-chain
  structure** (#49). Chain A got the ACE cap, every other chain got none, and
  the NME cap that belonged at the end of chain A was labelled chain A but
  written after the last chain. Each chain is now capped on its own, and the
  caps carry their chain's identifier instead of a hardcoded `A`. This also
  makes `--minimize` work on capped multi-chain structures: OpenMM found no
  template for the residue left before the misplaced NME, so minimization
  failed and generation silently returned the unminimized structure.
- **The `--visualize` viewer showed placeholder tags as text.** Its title and
  buttons read `[DNA]`, `[GHOST]`, `[RESTRAINTS]` and `[RESET]` (the Toggle Spin
  button was labelled `[RESET]` too), left over from replacing the source's emoji
  with ASCII. The labels are now plain text.

## [2.5.0] - 2026-12-13

### Upgrade notes
- **pytest now loads synth-pdb's plugin automatically** in any environment
  where synth-pdb is installed. It registers fixtures and a marker, and adds
  about 0.3 s to pytest's startup (it imports synth-pdb and Biotite). To turn
  it off, for speed or because its fixture names clash with yours, use
  `pytest -p no:synth_pdb` or `addopts = ["-p", "no:synth_pdb"]` in your
  pytest configuration.
- The Streamlit app moved from `streamlit_app.py` to `demo/streamlit_app.py`.
  Run it with `streamlit run demo/streamlit_app.py`.
- Seeded output is unchanged from 2.4.0.

### Added
- **pytest fixtures for synthetic structures.** Installing synth-pdb now makes
  `synth_pdb_structure`, `synth_pdb_file`, `synth_nef_file` and
  `synth_pdb_factory` available in any pytest suite, with no imports needed.
  They give small, seeded, cached structures (and matching NEF restraints) for
  testing structural-biology code; `@pytest.mark.synth_pdb(...)` picks the
  structure per test. Disable with `pytest -p no:synth_pdb`. See the new guide,
  "Use synth-pdb in your test suite".
- **Web demo, ready to host.** The Streamlit app moved to `demo/streamlit_app.py`,
  with its own `demo/requirements.txt` for Streamlit Community Cloud or Hugging
  Face Spaces. See the new "Web Demo" page.
- A 1280x640 social-preview image (`docs/images/social-preview.png`) and the
  script that builds it, `scripts/make_social_preview.py`.

### Changed
- **The web demo was rewritten so every control does what it says.** The old
  NMR tab reported data "exported to /outputs" without generating anything, and
  the Physics tab's settings were never used. The demo now builds real
  chemical shifts (CSV) and NOE restraints (NEF), validates each structure,
  takes a seed, and shows the `synth-pdb` command that reproduces the result.
  The stress-test presets explain what each one probes.

## [2.4.0] - 2026-12-13

### Upgrade notes
- **The validator now judges structures against real reference data**
  (MolProbity's Top8000 contours and Engh & Huber angles). It accepts much more
  of real proteins than before, and it may flag different residues than 2.3.0
  in your own structures. Generated helices, strands and PPII pass.
- **Multi-model files are validated one model at a time** (the first by
  default). Use `PDBValidator(..., model=k)` or `PDBValidator.validate_models()`
  to check other models.
- **Coordinates change for a given seed** in structures containing Leu, Gln or
  Asn, and in random coils whose first draw was a Ramachandran outlier.
- `get_rotamer_quality_report()` adds `allowed_rotamers_pct` and `outlier_pct`;
  the `tolerance` argument of `validate_side_chain_rotamers()` is ignored.
- Earlier wheels also installed stray `incubator` and `artifacts` packages.
  Upgrading with pip removes their files; an empty `artifacts` folder may remain
  in site-packages and can be deleted.

### Changed
- **The validator's Ramachandran and rotamer checks now use MolProbity's
  Top8000 reference data** (Richardson Lab, Duke University; CC BY 4.0;
  Williams et al. 2018, Hintze et al. 2016), shipped as
  `synth_pdb/reference_data/top8000.npz` (1.7 MB) and built by
  `scripts/build_top8000_grids.py`. The old checks used hand-drawn polygons with
  no left-handed or bridge region, and a short rotamer list matched within 40°
  with no symmetry handling. They flagged large parts of real proteins: the
  1.8 Å crystal structure 1UBQ got 5 Ramachandran and 31 rotamer violations
  (MolProbity reports no Ramachandran outliers for it). Now 1UBQ, 1PGB, 3E0H and
  1D3Z have no Ramachandran outliers, and rotamer outliers fell to 1–11%, all
  in older structures.
  - Ramachandran: separate contours for general, Gly, Ile/Val, pre-Pro,
    trans-Pro and cis-Pro residues; favored ≥ 2%, outlier below 0.05% (general)
    or 0.1% (others). Chain breaks are skipped.
  - Rotamers: every χ angle is scored, and the symmetric Phe/Tyr ring and
    Asp/Glu carboxylate are folded; outlier ≤ 0.3%, favored ≥ 2%.
    `get_rotamer_quality_report()` now also returns `allowed_rotamers_pct` and
    `outlier_pct`. The `tolerance` argument of `validate_side_chain_rotamers()`
    is ignored.
  - Bond angles: N-CA-C, CA-C-O and C-N-CA are compared with Engh & Huber (1991)
    means for general, Gly and Pro residues, and flagged beyond 4 standard
    deviations, MolProbity's cutoff. Before, all used a flat ±5° around the
    generator's construction angles (N-CA-C 110.0° instead of 111.2°). Passing
    `tolerance=` keeps the old rule, which the quality filter's features use.
  - `get_ramachandran_statistics()` now scores every chain; before, it read
    residue names from the first chain only and never applied pre-proline rules.
  - The quality filter is unchanged: its model was trained on features from
    the old polygons.
- **Leucine, glutamine and asparagine rotamers follow Top8000 frequencies.** The
  generator's Leu library included tt (a Top8000 outlier) and mp at 25%; its
  leading Gln rotamer (mp0, 70%) is a 3% rotamer that put OE1 against the
  backbone; Asn listed a rare chi2. All library rotamers now score as favored.
  This also removed most close contacts in strands and PPII (structures that
  would fail `--strict-clashes`: PPII 17 → 0 of 20, strands 4 → 1).
- Random coils use the same Top8000 contours to avoid Ramachandran outliers, and
  now also redraw a first draw that is an outlier.

### Fixed
- **The wheel installs only `synth_pdb`.** Package discovery searched the whole
  repository with setuptools' namespace-package rules, so the 2.3.0 wheel (and
  earlier ones) also installed the repository's `incubator/` and `artifacts/`
  directories as top-level packages named `incubator` and `artifacts`, which
  could shadow or collide with other packages. `packages.find` now includes
  `synth_pdb*` only.
- **The validator reads one model at a time.** A multi-model file, such as an NMR
  ensemble, was validated as if every model were part of one structure, with each
  atom on top of its copies, and checking a 20-model file (1PIT, 17,780 atoms)
  took many minutes. It now validates the first model by default, or another with
  `PDBValidator(..., model=k)`; `PDBValidator.validate_models()` checks each
  model separately. AtomArrayStack input works the same way. Only the first
  alternate location of each atom is read.
- **Much faster clash check.** The all-pairs Python loop (and a debug message
  formatted for every pair) is replaced by a k-d tree neighbour search, with
  identical results: about 18× faster on generated structures, and under a second
  for a real 900-atom protein.
- Inferred bonds (disulfides, hydrogens with non-standard names, peptide bonds
  to caps) now require a realistic length, so two atoms on top of each other are
  reported as a clash rather than treated as bonded.

## [2.3.0] - 2026-12-13

### Upgrade notes
- **Coordinates change for a given seed** in most structures: side chains that
  overlapped, any structure containing valine, helices with a proline after
  their first turn, random coils that needed a redraw, zinc ions whose centroid
  position was crowded, and the C-terminal OXT/HXT of every uncapped chain (and
  the last carbonyl O of NME-capped chains).
- **Random coils are less compact**, so fewer automatic disulfides form from a
  random-coil start (`--minimize` only bonds cysteines that start within 18 Å).
- **New validator warnings:** close contacts are now reported by
  `get_warnings()` (and as "Notes" in the CLI). They are not violations unless
  you pass `--strict-clashes` / `strict_clashes=True`, so `--guarantee-valid`
  behaves as before.

### Added
- **Close-contact warnings, and `--strict-clashes`.** The clash check only flags
  atoms closer than 0.5 Å. The validator now also reports close contacts: atoms
  at least three bonds apart that are closer than 2.2 Å (two heavy atoms), 1.3 Å
  (any pair with a hydrogen) or 1.8 Å (any pair with a metal ion). The limits come
  from the experimental structures in the repository, none of which has any
  close contact. By default they are warnings (`get_warnings()`, "Notes" in the
  CLI); with `--strict-clashes` or `PDBValidator(..., strict_clashes=True)` they
  count as violations. Most unminimized generated structures still have a few
  (see "What the clash check catches" in the docs), so combine
  `--guarantee-valid --strict-clashes` with `--minimize`.
- The validator now builds bonds from its own atom list, so AtomArray input (as
  used by the CLI) gets side-chain bonds instead of backbone bonds only. It also
  bonds HIE/HID/HIP/CYX residues, disulfides, peptide bonds to caps and other
  non-standard residues, and hydrogens with non-standard names (e.g. NMR "HN").

### Fixed
- **The C-terminal carboxyl oxygens no longer overlap.** The walk places the last
  residue's O, but OXT and its hydrogen HXT came from the residue template in the
  template's own orientation. In every generated linear chain, OXT sat 0.6 Å from
  O (O–C–OXT about 26° instead of about 120°) and HXT 1.2 Å from O. The
  validator missed it because its clash limit is 0.5 Å. OXT is now turned to sit
  opposite O about the CA–C bond, and HXT syn to O, keeping the template's bond
  lengths and angles (O–OXT 2.2 Å, O–HXT 2.4 Å). Capped termini are unaffected.
- **Zinc ions are no longer placed on top of other atoms.** With the default
  `--metal-ions auto`, a detected zinc site's ion went at the centroid of its
  four ligands, which before minimization can be up to 40 Å apart; the centroid
  often fell on the backbone. In a 30-residue helix of ACDEFGHIKLMNPQRSTVWY…,
  every ion had another atom within about 1 Å (as close as 0.24 Å), and 4 of 20
  seeds failed the validator. The ion now goes at the centroid only if no other
  atom is within 2.6 Å, and otherwise at the nearest clear point
  (`cofactors._clear_ion_position`, deterministic). Every ion now keeps at least
  2.6 Å from non-ligand atoms, and no seed fails on zinc. Minimization still
  pulls the ligands onto the ion.
- **The NME cap's nitrogen no longer sits on the last carbonyl O.** `--cap-termini`
  placed the NME nitrogen for ψ = 135° but left the last residue's carbonyl O
  where the free C-terminus had put it, so N was 0.9 Å from O (O–C–N about 40°
  instead of about 122°). The O is now re-placed in the new peptide plane
  (O–N 2.24 Å, O–CH3 2.75 Å). Found by the new close-contact check.
- **Random coils no longer run back through themselves.** Each residue drew its
  (φ, ψ) independently, so longer coils often put distant backbone atoms on top
  of each other. Before keeping a random-coil residue's angles, the generator now
  predicts where its C, O and Cβ and the next residue's N and Cα will land, and
  redraws if any would hit an earlier residue (heavy atoms ≥ 3.0 Å, N–O ≥ 2.6 Å,
  Cα–Cα ≥ 5.0 Å for residues four or more apart and ≥ 4.5 Å for residues three
  apart). Redraws that would be Ramachandran outliers are skipped. If a chain
  boxes itself in, it is rebuilt from the start, up to five times. A coil whose
  first draws never crossed is unchanged, and other conformations are unaffected.
  Over 60 seeds, validator failures fell from 18 to 0 (10 residues), 38 to 2 (20),
  48 to 7 (30), 52 to 11 (40) and 59 to 22 (60); the remaining failures are mostly
  side chains with no clash-free rotamer. The share of residues in the helical
  region changed little (54% → 51%).

  Coils are also less compact, because they no longer pass through themselves
  (human EGF, 53 residues: mean Cα radius of gyration about 13 → 16 Å; real
  unfolded proteins of this length are near 21 Å). Cysteines therefore start
  farther apart, and `--minimize` only bonds pairs that start within 18 Å, so
  fewer disulfides form from a random-coil start. For human EGF, all three
  disulfides are reachable for 35 of 200 seeds, down from 81.
- **Generated side chains no longer overlap other residues.** Each rotamer was drawn
  before the residues after it were built, so nothing stopped two side chains from
  landing on top of each other. For example, ACDEFGHIKLMNPQRSTVWY built as a helix
  failed synth-pdb's own validator for 14 of 20 seeds, most often a Trp19 ring
  hydrogen 0.4 Å from Arg15 CB. A new pass (`synth_pdb/clash_repair.py`) re-draws
  only the overlapping side chains, from the same backbone-dependent rotamer set
  the validator checks, using the seeded RNG. Over 20 seeds, validator failures
  fell from 14 to 1 (20-residue helix), 17 to 1 (30-residue helix), 20 to 2
  (60-residue helix) and 11 to 0 (30-residue strand). It adds about 0.7 s to a
  200-residue helix.
- **No cis-prolines inside helices.** A cis peptide bond reverses the chain, so with
  helical residues on both sides the helix folded back through itself (CA–CA
  2.2 Å). Prolines with at least three helical residues on each side of the bond
  now stay trans; elsewhere `--cis-proline-frequency` applies as before.
- **Valine rotamer frequencies were reversed.** The library made g− (χ1 = −60° to
  CG1) the dominant valine rotamer (0.90 in helices), which puts CG2 1.85 Å from
  the carbonyl O three residues back. Valine is mostly trans: t 73%, m 20%, p 7%
  (Lovell et al. 2000). Helical valines are now t 0.85, strand valines t 0.60.
- **A proline inside a helix no longer overlaps the turn before it.** In an ideal
  helix the proline ring sits 1.0–2.0 Å from the carbonyl O of residues i−3 and
  i−4, in every seed. Both generators now open the turn ahead of a mid-helix
  L-proline (ψ of residues i−4, i−3 and i−2 set to −40°, −30° and −35°; all still
  in the favored helix region), which moves the ring to about 2.5 Å or more. A
  proline in a helix's first turn is unchanged. With metal ions off, validator
  failures over 20 seeds fell from 3 to 0 for a 60-residue helix, and from 1 to 0
  for the 20- and 30-residue helices. This is a minimal geometric fix, not a model
  of real proline kinks: it adds only a few degrees of bend.
- `reconstruct_sidechain` (used by `--optimize`) moved every atom of the residue,
  including the carbonyl O and amide H that are placed in the peptide plane. It
  now moves side-chain atoms only, and takes a `chain_id` for multi-chain
  structures.

### Documentation
- The validator's clash check is now documented as lenient: it flags only atoms
  closer than 0.5 Å (or non-adjacent Cα atoms closer than 3.0 Å), so passing it,
  including with `--guarantee-valid`, does not mean a structure is clash-free. The
  features list no longer says it checks van der Waals overlap, which it only logs.

## [2.2.0] - 2026-12-12

### Fixed
- **Minimizing structures with disulfides is up to 4× faster and less variable.**
  The stiff pull force that closes S–S bonds stayed on for the whole minimization.
  At that stiffness, single-precision rounding alone exceeds the convergence
  tolerance, so the minimizer ran until it stalled. Now it is switched off after a
  200-iteration closure stage, and the force field's own S–S bond holds the bond.
  For human EGF (seeds 4–6, single-threaded), runs took 157–449 s instead of
  294–1,303 s, still formed all three disulfides, and had fewer validator
  violations. Structures with disulfides or salt bridges (but not head-to-tail
  cycles) now also use the normal tolerance and honor `minimization_max_iter`;
  before, they ignored it and minimized without limit at a 10× tighter tolerance.
  Output coordinates for these structures differ from earlier versions.
- **Seeded energy minimization and equilibration are now reproducible.** Two
  `--minimize --seed N` runs used to differ by 0.03–0.2 Å per atom. OpenMM's
  `Modeller.addHydrogens` placed hydrogens using Python's global `random`, on a
  platform synth-pdb didn't choose. The macrocycle "jiggle" step used `np.random`.
  The Langevin integrator was unseeded, and multi-threaded and GPU platforms add up
  forces in varying order. Seeded runs now seed all of these, then restore the
  caller's random state. They run single-threaded on the CPU platform unless
  `--platform` is given. This makes seeded minimization 2–4× slower on CPU-only
  machines, and 10–20× slower where unseeded runs would use a GPU. Pass
  `--platform CUDA` (or another GPU platform) to keep the speed, with a warning that
  results may not repeat exactly. Unseeded runs are unchanged.
- `test_sfti1_example` failed intermittently in CI (no `SSBOND` in an unseeded run);
  it now passes a seed.

### Changed
- CI runs in two tiers. Pull requests run 4 jobs with tests in parallel and without
  tests marked `slow` (45 tests). Pushes to `master`, a nightly schedule and manual runs
  use the full 16-job matrix with every test. Lint and type checks run once per workflow
  instead of in every job, and a new push to a PR cancels its stale run. `pytest-xdist`
  is in the `dev` extra. Parallel test runs pin OpenMM to single-threaded CPU
  (`tests/conftest.py`), because worker processes sharing a GPU through OpenCL can
  deadlock on macOS. CONTRIBUTING and the testing guide describe the quick
  (`pytest -n auto -m "not slow"`) and full (`pytest -n auto`) runs.
- CI uses `pytest-xdist`'s `--dist worksteal`, so an idle worker takes queued tests
  from a busy one. With the default scheduling, one master run spent 38 minutes with a
  worker idle while about 9% of the suite waited behind a 55-minute minimization test.
  Each test now fails after an hour (`pytest-timeout`, in the `dev` extra), and CI
  jobs have time limits (lint 15 min, quick 45 min, full 180 min) instead of GitHub's
  6-hour default.
- `test_human_egf_example` now passes `--seed 4`. Unseeded, its disulfide-closure
  minimization took 8–55 minutes in CI, close to the new one-hour test limit.
  It also checks that all three EGF disulfides form.
- Retrained the `--quality-filter` model (`quality_filter_v2.npz`, replacing
  `quality_filter_v1.joblib`); scores differ from 2.1.0. The previous model had only
  alpha helices as good examples, and labelled `random` coils as bad even though
  they are valid structures since 2.1.0. Its perturbed bad examples also lost their
  B-factors, so one feature leaked the label. The new training set has validator-clean
  alpha, beta, PPII and random-coil structures as good examples. Its bad examples are
  coordinate noise, steric clashes, and scrambled or heavily drifted torsions. Held-out
  accuracy is 98%, and every sample kind is at least 91%.
- The quality-filter model is stored as plain NumPy arrays and evaluated with NumPy.
  `--quality-filter` now works with the base install, loading it never unpickles, and
  scikit-learn upgrades can no longer break it. The `scikit-learn<1.10` cap is removed.
  scikit-learn (`synth-pdb[ai]`) is only needed to retrain the model or to load a custom
  `.joblib` model.
- Citation title is now "synth-pdb: Reproducible Synthetic Protein Structures and
  Simulated Experimental Data" (was "Realistic Protein Structure Generator"), with the
  abstract and keywords updated to match, in `CITATION.cff`, `.zenodo.json`, the README
  and the docs. Zenodo applies the new title from the next release; earlier versions
  keep their titles.
- The source distribution no longer includes `bioconda_recipe/` (new `MANIFEST.in`). The
  recipe pins the published sdist's SHA-256, so the bundled copy was always one release
  behind; Bioconda builds from its own recipe.

## [2.1.0] - 2026-12-10

Generated coordinates for a given seed differ from 2.0.0 because of the
geometry fixes below. Each PDB header now records the synth-pdb version, so
older files remain traceable.

### Fixed
- **Side-chain rotamers**: the generator now applies every chi angle of the
  selected rotamer (chi1-chi4), not only chi1. Previously chi2+ were left at the
  ideal-template values, so the built-in validator flagged most default
  structures as rotamer outliers.
- **Peptide-plane geometry**: the carbonyl O(i) and amide H(i+1) are now placed
  in the plane of their peptide bond in both `generate_pdb_content` and
  `BatchedGenerator`. A fixed N-CA-C-O dihedral of 180 degrees pushed O out of
  plane (into the next residue's H for beta strands).
- **Random conformations**: the psi chosen for each residue is now reused when
  placing the next residue. It was previously re-sampled, pairing phi from one
  Ramachandran basin with psi from another; the same bug meant `--drift`
  noise on psi never reached the coordinates.
- **Proline phi**: preset conformations no longer give proline the
  physically impossible beta/extended phi (-135/-120 degrees); proline uses
  phi = -65 degrees where the preset falls outside its allowed range.
- **Rotamer library selection**: generator and validator now use one shared
  rule (`rotamer_backbone_class`) to choose alpha vs beta rotamer sets; the
  validator accepts either set for residues with undefined phi (N-terminus).
- Together these take default 15-residue structures from 4-22 validator
  violations to ~0, so `--guarantee-valid` succeeds in a few attempts instead
  of exhausting `--max-attempts`.
- `--minimize` / `--equilibrate` without OpenMM now exit with an error
  (`ImportError` from the Python API) instead of writing an un-minimized file
  whose header claimed minimization.
- `--mode cryo-em` without `mrcfile` now exits with an install hint instead of a
  traceback; SAXS and cryo-EM errors point to the matching extras.
- Cap scikit-learn below 1.10 in the `ai`, `gnn`, `full` and `dev` extras: the
  bundled quality-filter model cannot be loaded by scikit-learn 1.10, which made
  `--quality-filter` silently skip filtering.

### Added
- `synth-pdb --version`.
- PDB headers record the synth-pdb version and the exact command line
  (previously a partial reconstruction that omitted many flags).
- `PDBValidator.get_warnings()`: sequence-composition heuristics (e.g. odd
  cysteine count) are reported as warnings by `validate_all()` and no longer
  count as structural violations, so they cannot block `--guarantee-valid`.
- `synth_pdb.main.build_parser()`, a generated "Complete Option Reference" in
  the CLI docs (`scripts/generate_cli_reference.py`), and a test that fails if
  the docs mention flags the CLI does not accept.

### Documentation
- Rewrote the README as a short landing page (pitch, install, quick start, Python API,
  audiences, starter tutorials, citation). It renders on both GitHub and PyPI.
- Moved all former README-only material, unchanged apart from link updates, to the docs
  site: Feature Overview, Tutorial Catalog & Learning Paths, Understanding the PDB Output,
  CLI Options Explained, CLI Cookbook, Biophysics 101, Glossary, References, detailed
  limitations and project structure. The Documentation Map lists where each section went.
- Docs home page, documentation map and citation page updated to match; citation page now
  uses the CITATION.cff title and Zenodo DOI. Remaining `github.com/elkins/...` links
  point to `elkins-lab`.

### Changed
- Requires Python 3.11+ (3.10 reached end of life and was not tested in CI).
- Package metadata points to the `elkins-lab` repository and documentation
  site; `CITATION.cff` and the bioconda recipe are updated to 2.0.0.

### Removed
- Documentation for flags the CLI never accepted: `--minimization-k`,
  `--minimization-max-iter`, `--mutation-rate` and `--rmsd-max` (README) and
  `--grid-spacing` and `--saxs-points` (CLI reference).

## [2.0.0] - 2026-12-07

### Added
- Added scientific scope guidance distinguishing synthetic construction targets from experimental native structures.
- Added optional `physics`, `saxs`, `cryo-em`, and `acceleration` install extras, plus a `full` extra for users who need the broader integrations.

### Changed
- Simplified the README onboarding path and clarified appropriate uses and limitations of generated structures.
- Moved OpenMM docking imports to the docking path so core CLI startup does not require OpenMM.
- Updated release instructions and helper tooling for tag-based `setuptools_scm` versions and PyPI Trusted Publishing.
- Updated batch generation, benchmark, and performance documentation to qualify what current metrics establish.
- Included compatibility fixes for current Biotite and typing APIs.

### Documentation
- Corrected API examples to match the current `PeptideGenerator` / `generate_pdb_content`, `PeptideResult.pdb` / `save()`, and `PDBValidator` interfaces.
- **Documentation history:** Earlier examples used `generate_structure`, `validate_structure`, `PeptideResult.to_pdb()`, and validation report keys such as `ramachandran_favoured`, `rotamer_outliers`, and `clashscore`. These names and report fields are not part of the current public API. The current validator reports detailed violations through `PDBValidator.get_violations()`; the earlier examples have been replaced rather than retained as runnable instructions.
- Corrected the browser viewer description: the current initial display is cartoon / spectrum, not B-factor coloring. B-factors remain present in generated structures and are discussed in the relevant scientific documentation.

## [1.39.0] - 2026-06-29

### Added
- **Dynamic Versioning**: Transitioned to `setuptools_scm` for dynamic version management, ensuring synchronization across the package.
- **Interactive Tutorials**: Added distance geometry and Ramachandran explorer tutorials to the documentation.
- **Modern Badges**: Updated documentation with modern Shields.io and Colab badges.

### Fixed
- **Colab Notebook Compatibility**: Resolved `numpy<2` conflicts and py3Dmol WebGL context exhaustion issues to stabilize Jupyter Notebook execution in Google Colab.
- **Biophysical Validation**: Corrected Histidine tautomer recognition and $i, i+4$ salt bridge formation logic.
- **Type Checking**: Resolved extensive `mypy` typing errors related to Matplotlib, Numba, and array shape warnings.

## [1.38.1] - 2026-06-07

### Added
- Added interactive Electrostatic Surfaces & pH Titration Lab Jupyter Notebook tutorial.

### Fixed
- Resolved `NamedTemporaryFile` permission issues causing test failures on Windows.
- Resolved HuggingFace cache loading `TypeError` on Windows by explicitly setting `HF_HOME`.

### Security
- Removed compromised `polyfill.io` CDN script from MkDocs configuration to resolve supply-chain vulnerability.

## [1.38.0] - 2026-06-02

### Added
- **New Visual Lab Tutorials**: Added five new substantive 'Lab' experiences (Mirror World, Molecular Machine, Prion Chameleon, etc.) with enhanced visualisations and interactive mechanics.
- **Modern JAX Stack Support**: Updated core dependencies to support the latest JAX/NVIDIA stack and lifted version caps for broader environment compatibility.

### Changed
- **SAXS Module Extraction**: Extracted heavy SAXS simulation logic into the standalone `synth-saxs` package. The `synth_pdb.saxs` module is now a compatibility shim, reducing the core package footprint while maintaining backward compatibility.
- **Numpy 2.0 Compatibility**: Extensive codebase updates to ensure full compatibility with Numpy 2.x while maintaining support for 1.x.

### Fixed
- **RDC Q-Factor Edge Cases**: Refactored Q-factor calculation to correctly return `nan` for empty datasets, preventing false "perfect agreement" signals in automated pipelines.
- **CI Robustness**: Resolved several systemic CI failures related to environment-specific paths and library warnings.
- **Type Safety**: Expanded type annotations across geometry and biophysics modules to ensure strict `mypy` compliance.

## [1.37.0] - 2026-05-14

### Added
- **Modern Formats Support**: Native support for mmCIF (PDBx) and BinaryCIF (BCIF) output via the `--format` flag.
- **Massive Protein Support**: Ability to generate structures with over 99,999 atoms and 62 chains using the CIF format.
- **BinaryCIF Export**: High-performance binary format for AI pipelines and web-based visualization (Mol*).
- **Interactive Tutorials**: Restored and improved interactive Jupyter Notebooks for NeRF geometry and protein quality assessment.
- **ASCII-Only Standard**: Package-wide migration to ASCII-safe strings to prevent encoding crashes in restricted terminal environments.

### Fixed
- **Core Performance**: Vectorized B-factor and occupancy calculations using NumPy, resulting in >10x speedup for large protein generation.
- **Validator Optimization**: Significant performance improvements to `PDBValidator` for large structures.
- **Reproducibility**: Restored strict seed propagation for all generation modes and formats.

## [1.36.0] - 2026-05-04

### Added
- **Enhanced Prompt Transparency**: The CLI now explicitly logs interpreted command-line arguments when using the `--prompt` interface, providing full visibility into how the LLM maps natural language to biophysical parameters.
- **Intelligent CLI Logging**: Implemented a custom `CLIFormatter` that keeps standard output clean while explicitly labeling `WARNING:` and `ERROR:` messages for improved diagnostic visibility.
- **Robust Prompt Documentation**: Added a "Tips for Reliable Generation" section to the Prompt-to-Protein guide, covering SLM hallucination management and clinical phrasing best practices.
- **Explicit GPU Control**: New `--platform` and `--precision` flags for OpenMM-driven energy minimization, allowing users to force `CUDA`, `Metal`, or `OpenCL` platforms and choose between `single`, `mixed`, or `double` precision for optimized performance.
- **Physics Progress Tracking**: Integrated `LoggingMinimizationReporter` to provide real-time energy convergence feedback during minimization at the `DEBUG` level.
- **Hardware Acceleration Benchmark**: New `scripts/benchmark_hardware.py` utility to quantify performance gains across different compute platforms (CPU vs GPU).

### Fixed
- **Metal Coordination Realism**: Refactored the Zinc Finger detection logic to require ligands from 4 unique residues (chain + residue ID mapping). This eliminates false-positive coordination sites caused by "double-counting" multiple atoms (e.g., His NE2/ND1) from the same residue.
- **CLI Logging Stream**: Standardized logging output to `stderr` to ensure compatibility with shell piping and automated test suites.
- **Memory Management**: Implemented caching for functional OpenMM platforms and improved cleanup in `simulate_trajectory` to resolve intermittent memory leaks and redundant initialization overhead.
- **Dependency Stability**: Explicitly excluded buggy OpenMM versions (8.5.0, 8.5.1) to protect against known upstream memory leaks.

## [1.35.0] - 2026-05-02

### Added
- **Circular Dichroism (CD) Simulator**: New `synth_pdb.cd_simulator` module for generating synthetic Far-UV CD spectra from 3D structures.
- Interactive CD Lab tutorial in `examples/interactive_tutorials/`.

## [1.34.2] - 2026-04-28

### Fixed
- **BMRB Validation Pipeline**: Updated `PDBValidationAPI` to use the unified PDBe v2 API, resolving 404 errors during metadata retrieval. Added a compatibility shim to maintain support for legacy field names in existing tutorials.

## [1.34.1] - 2026-04-27

### Added
- **Updated Gallery Images**: Enhanced visual snapshots in the examples gallery for better structural clarity.
- **Version Synchronization**: Unified version metadata across documentation header, PyPI badges, citation guides, and Streamlit app.

## [1.34.0] - 2026-04-27

### Added
- **High-Fidelity SAXS Visualization**: Integrated Standard, Kratky, and Guinier plots into the CLI and core library for biophysical assessment of protein folding and dimensions.
- **Scientific Rigor Suite**: New automated validation against peer-reviewed benchmarks (Waasmaier & Kirfel 1995 for form factors; Kratky & Porod 1949 for folding signatures).
- **Multi-Modal Dataset Factory**: New `scripts/build_multimodal_dataset.py` for high-throughput generation of synchronized PDB, MRC, SAXS, and NMR data for AI training.
- **Robust Sequence Parsing**: Support for 4-letter D-amino acid shorthands (DALA, dALA) and Selenocysteine (SEC/U).
- **Interactive Cryo-EM & SAXS Lab**: New tutorial showcasing ensemble-averaged density and scattering simulation.
- **Embedded Gallery Visuals**: Added snapshots for all major structural types in the examples documentation.

### Fixed
- **CLI Robustness**: Fixed `docking` mode to support on-the-fly generation from sequence strings.
- **PDB Compliance**: Updated atom formatting for 2-character elements (like Selenium) to meet rigorous PDB standards.
- **Browser Automation**: Mocked `webbrowser` in test suites to prevent unintended popup windows during CI runs.

## [1.33.0] - 2026-04-26

### Added
- **Comprehensive API Documentation**: 11 new modules fully documented including `cryo_em`, `saxs`, `docking`, `cofactors`, and `special_chemistry`.
- **New Interactive Tutorials**:
    - `cryo_em_saxs_lab`: Visualizing resolution and conformational heterogeneity.
    - `bmrb_validation`: Programmatic validation against experimental NMR data.
- **Multimodal Science Guide**: New guide explaining integrated scientific workflows.
- **Enhanced Ensemble Support**: Added `PeptideGenerator.generate_ensemble()` for high-performance vectorized generation.

### Fixed
- **Memory Leaks**: Resolved critical memory leaks in OpenMM physics engine and `BatchedGenerator` template caching.
- **Tutorial Modernization**: Updated `gfp_molecular_forge` and `neural_nmr_pipeline` to use the latest APIs.
- **Test Integrity**: Standardized documentation integrity tests and added coverage for new features.

## [1.32.0] - 2026-04-24

### Added
- **AI Mode: Structure Clustering**: Implemented RMSD-based clustering for protein conformational ensembles.
    - New CLI flag: `--mode ai --ai-op cluster`
    - Supports `--input-pattern` (glob) and `--n-clusters`.
    - Automatically superimposes structures to a reference before clustering.
    - Exports representative "medoid" structures for each cluster to a user-defined directory.
- **Improved Testing**: Added `tests/test_clustering.py` for full-workflow CLI validation.

## [1.31.0] - 2026-04-24

### Added
- **GNN Quality Filter Calibration**: New sensitivity suite in `tests/test_gnn_calibration.py` validating that the GNN model correctly responds to coordinate noise, steric clashes and backbone distortions.
- **Comprehensive Testing Suite**: Added massive coverage expansion for evolution kernels, packing algorithms, scoring functions and geometric edge cases (RMSD/superposition).
- **Non-Standard Residue Support**: Enhanced chemical shift and RDC predictors to gracefully handle non-standard residues (PTMs, D-amino acids) while maintaining pedagogical documentation density.
- **Local Notebook Validation**: Added scripts and environment setups (`scripts/setup_colab_venv.sh`, `test_notebooks_local.sh`) to verify tutorial notebooks in a production-like local environment.

### Fixed
- **D-Amino Acid Stereochemistry**: Corrected critical bugs in D-amino acid generation, ensuring biophysically accurate backbone mirroring and side-chain placement.
- **Chiral NMR Inversion**: Implemented a dual-pass coordinate inversion strategy for D-amino acid chemical shifts, ensuring predicted values respect chiral symmetry.
- **Physics Engine Stability**: Resolved memory leaks and ensured consistent implicit solvent behavior across the `EnergyMinimizer` pipeline.
- **Generator Parity**: Guaranteed 1:1 structural parity between `BatchedGenerator` and the standard `PeptideGenerator`.
- **CLI Robustness**: Strengthened argument validation in `main.py` and added regression tests for CLI flag collisions.
- **PTM Template Mismatch**: Fixed an issue where PTM residue templates (SEP/TPO/PTR) were incorrectly handled during physics preprocessing.

### Changed
- **Documentation Density**: Significantly increased inline "Educational Notes" in `coupling.py`, `msa.py` and `physics.py`.
- **CI Modernization**: Added Numpy 2.3.5 to the automated test matrix; refactored the J-Coupling shim for structural TDD.

## [1.30.0] - 2026-04-22

### Added
- **New Documentation Pages**:
  - `docs/api/rdc.md`: Full API reference for `synth_pdb.rdc` — Saupe-matrix RDC back-calculation, Q-factor interpretation table, alignment media comparison and complete workflow example.
  - `docs/api/ensemble.md`: Full API reference for `synth_pdb.ensemble` — `DAOPCalculator`, `EnsembleStatistics`, and `QualityAssessment` with Tejero 2013 quality thresholds.
  - `docs/science/ensemble-analysis.md`: Science background page explaining DAOP circular statistics, coordinate RMSD/RMSF, medoid selection, and IDP ensemble caveats.
- **Documentation Expansions**:
  - `docs/getting-started/first-structure.md`: Rewrote stub into a full 5-step walkthrough (generate → visualise → validate → minimise → Python API).
  - `docs/physics.md`: Added `simulate_trajectory()` section with Kabsch-aligned RMSF example and autodoc integration.
  - `docs/nmr.md`: Expanded from 26-line stub to comprehensive coverage of all NMR observables (NOE/NEF, chemical shifts, relaxation, RPF scores, RDCs, J-couplings).
- **README Additions**:
  - Added 6 new feature blocks: RDC module, NMR Ensemble Analysis, MSA Co-Evolution, PLM Embeddings, GNN Quality Scorer, and Engh & Huber / Top2018 validation details.
  - Updated project structure tree to reflect current 30+ module layout including `geometry/`, `ensemble/`, `quality/gnn/`, `rdc.py`, `msa.py`, `plm.py`.
  - Added 20 new glossary entries (BMRB, DAOP, DCA, Engh & Huber, ESM-2/PLM, GNN, IDR/IDP, Kauzmann, Magic Step, MCMC, Orientogram, pLDDT, Potts Model, PPII, PRE, Q-factor, RDC, RMSF, Saupe Matrix, Top2018).
  - Added 11 new references (Engh & Huber 1991, Hyberts 1992, Tejero 2013, Tjandra & Bax 1997, Saupe 1968, Morcos 2011, Lin 2023, Jumper 2021, Ruff & Pappu 2021, Clore & Iwahara 2009, Cornilescu 1998).

### Fixed
- **Docs site badges**: Replaced broken `Open in Colab` badge (pointed to non-existent `demo.ipynb`) with correct link to `examples/interactive_tutorials/virtual_nmr_spectrometer.ipynb`.
- **PyPI badge**: Replaced unreliable `badge.fury.io` endpoint with live `shields.io/pypi/v` badge.
- **mkdocs.yml**: Added `api/rdc.md` and `api/ensemble.md` to the API Reference nav; added `science/ensemble-analysis.md` to the Scientific Background nav.

## [1.29.0] - 2026-04-20

### Added
- **Aggressive Scientific Validation Framework**: Implemented a comprehensive, evidence-based quality filter in `PDBValidator` that proactively defends generated models using peer-reviewed biophysical standards.
  - **Engh & Huber Z-Scores**: Integrated backbone geometry validation against the landmark Engh & Huber (1991) standard deviations for bond lengths and angles.
  - **Dunbrack Rotamer Quality**: Added sidechain packaging assessment based on the Dunbrack Rotamer Library, ensuring models follow natural PDB conformational probabilities.
  - **SASA-based Burial Validation**: Implemented `calculate_residue_sasa()` using the Shrake-Rupley algorithm (via `biotite`) and a "Burial Ratio" metric to verify hydrophobic core formation (Kauzmann 1959).
  - **Modern Geometric Standards**: Upgraded Ramachandran validation logic to align with the high-resolution Top2018 dataset (~15,000 chains).
- **Structural Integrity Report**: New `get_quality_report()` method providing a multi-layered defense (Geometry + Physics + Biophysics) for structural plausibility.
- **NMR Integrations**: New validation tests against **mirror-image Protein G (BMRB 36464)** and **AI-refined Influenza NS1B-CTD (BMRB 51544)**.

### Fixed
- **Backbone Superimposition**: Corrected a critical regression where 4-atom superimposition caused backbone distortions. Restored stable 3-atom transformation (N, CA, C) for consistent global frame orientation.
- **D-Amino Acid Chirality**: Fixed torsion negation logic to correctly handle mirror-image proteins via sidechain reflection while maintaining standard L-conformation backbone traces.
- **CI/CD Cleanup**: Resolved numerous `mypy` and `ruff` issues across the source package; implemented warning filters to suppress external library noise (e.g., `biotite` deprecations).

## [1.28.0] - 2026-04-04

### Added
- **New Ensemble Module** (`synth_pdb.ensemble`): A new subpackage housing
  NMR ensemble analysis algorithms, extracted from `pdbstat-python` and
  elevated to a general-purpose, scientifically validated library.
- **`DAOPCalculator`** (`synth_pdb.ensemble.daop`): Implements the circular
  order-parameter formula from Hyberts et al. (1992) *Protein Science* 1:736
  for quantifying dihedral angle consistency across an NMR ensemble.
  Includes `calculate_order_parameter`, `find_well_defined_residues`
  (PDBStat S(φ)+S(ψ) ≥ 1.8 convention), and `calculate_backbone_daop`.
- **`EnsembleStatistics`** (`synth_pdb.ensemble.statistics`): Typed dataclass
  replacing plain `Dict[str, float]` for ensemble quality metrics (pairwise
  RMSD, RMSF, medoid, well-defined residues) with `precision` and
  `overall_quality` computed properties and `to_dict`/`from_dict` round-trips.
  Quality thresholds from Tejero et al. (2013) *J Biomol NMR* 56:337.
- **`QualityAssessment`** (`synth_pdb.ensemble.statistics`): Lightweight typed
  dataclass for the precision/overall-quality assessment pair.

---

## [1.27.0] - 2026-03-30

### Added
- **New Geometry Module** (`synth_pdb.geometry`): Modernized core protein geometry logic based upon `pdbstat-python`, including symmetry-aware RMSD calculation and rigid-body superposition.
- **Improved J-Coupling Prediction**: Updated `tests/test_coupling.py` to support `NaN` key exclusions in the latest `synth-nmr` predictor.
- **Extensive Geometry Testing**: Added edge-case kernels tests for RMSD, dihedral angles and Kabsch superposition.

### Fixed
- **Geometric Strain Formula**: Corrected calculation of omega dihedral deviation from 180° for consistent residue strain reporting.
- **Generator Robustness**: Resolved systemic `TypeError` regressions caused by `pytest-cov` environment interference with `numpy._NoValueType`.

### Changed
- **Dependency Update**: Bumped `synth-nmr` dependency to `>=0.9.0` for improved physical validation and J-coupling support.
- **CI/CD Stabilization**: Hard-pinned documentation dependencies (`mkdocstrings`, `mkdocstrings-python`, and `pygments`) to ensure build site reproducibility and resolve `NoneType` errors in the MkDocs pipeline.

---

## [1.26.0] - 2026-03-29

### Added
- **MSA Modernization**: Completely overhauled `synth_pdb.msa` to simulate biologically grounded evolutionary constraints.
  - Added $O(1)$ Delta-Energy evaluation (`calculate_delta_energy`) yielding a ~500x acceleration in MSA generation via Metropolis-Hastings sampling.
  - Implemented the "Magic Step" coupled mutations allowing the MCMC simulation to simultaneously mutate contacting residues (defaults to 20% proposal rate).
  - Added SASA Selective Pressure via `rel_sasa` enforcing geometric isolation of the hydrophobic core.
  - Expanded Potts Model `J_ij` coupling to factor in Electrostatic Salt Bridges (rewards) and Repulsions (penalties).
- **Expanded Physics Testing Suite**: Added dedicated `test_physics_expansion.py` boosting the physics engine coverage layout (fixing systemic segmentation faults driven by template caching errors).
- **Formalized Docstrings**: Embedded the biological rationale of Hydrophobic Collapse and "Magic Steps" directly into the algorithm source code as dense "Educational Notes" and created a dedicated MkDocs "Co-Evolution" background page.

### Fixed
- **Type Checking Strictness**: Fixed an unhandled `mypy` typing coercion causing the energy matrices to leak generalized `Any` objects.

## [1.25.0] - 2026-03-10

### Changed

- **Dependency Update**: Required `synth-nmr>=0.8.0` to incorporate the latest NMR simulation engine improvements and physical validator updates.

## [1.24.0] - 2026-03-08

### Added

- **Synthetic MSA Generation with Co-Evolution** (`synth_pdb/msa.py`): New generative workflow simulating Markov Chain Monte Carlo (MCMC) evolution over a 3D structural Potts Model, enabling zero-shot generation of deep multiple sequence alignments to test DCA/AlphaFold inputs.
- **MSA Mutual Information Tutorial** (`examples/interactive_tutorials/coevolution_msa_factory.ipynb`): New interactive Jupyter notebook visually demonstrating how the physics-based MCMC sampler enforces co-evolution signals that recover the 3D contact map.
- **High-Density Physics Documentation Suite**: Massively expanded the inline educational docstrings across `synth_pdb/physics.py` (>60% line density), exposing the physical rationale behind NVT Langevin dynamics, Amber forcefields, implicit solvents, and metadata restoration strategies.

## [1.23.0] - 2026-03-07

### Added

- **IDP Conformational Ensembles Tutorial** (`examples/interactive_tutorials/idp_ensemble_validation.ipynb`): New interactive notebook validating synthetic IDP ensembles mathematically and visually against $1/r^6$ Paramagnetic Relaxation Enhancement (PRE) NMR phenomena.
- **AlphaFold pLDDT vs NMR S² Tutorial** (`examples/interactive_tutorials/alphafold_vs_nmr_dynamics.ipynb`): New interactive notebook modeling an unstructured loop to demonstrate the inverse correlation between static AI prediction confidence (pLDDT) and physical NMR flexibility.
- **IDP Theoretical Physics Documentation** (`docs/science/idp-dynamics.md`): Added comprehensive biophysical theory documentation explaining how the `BatchedGenerator` successfully handles intrinsically disordered regions compared to rigid crystalline tools.

### Fixed

- **Py3Dmol Widget Crash on Local Jupyter**: Replaced IPyWidgets `HBox` layout with Py3Dmol's native `viewergrid=(1,2)` API across tutorials. This stops localized browser javascript injection blocks from breaking dual-viewer structures (fixing "3Dmol.js failed to load" spam).
- **GitHub Actions Formatting CI**: Ran `ruff check --fix .` across the codebase, fixing un-sorted imports and line-length breakages introduced by `physics.py` trajectory logging features, restoring a completely 'green' `test.yml` CI workflow.

---

## [1.22.0] - 2026-03-05

### Added

- **Residual Dipolar Coupling (RDC) module** (`synth_pdb/rdc.py`): New `calculate_rdcs()`
  function implementing the Saupe-matrix formalism for computing backbone N–H RDCs given
  an alignment tensor defined by axial component `Da` and rhombicity `R`.
- **RDC tutorial notebook** (`examples/interactive_tutorials/rdc_alignment_explorer.ipynb`):
  Standalone Colab-compatible notebook demonstrating RDC calculation, Q-factor
  validation against published ubiquitin data (1D3Z), and interactive alignment-tensor
  exploration.
- **Virtual NMR Spectrometer — RDC section** (`virtual_nmr_spectrometer.ipynb` cells
  13–14): Interactive RDC fingerprint panel with `ipywidgets` sliders for `Da` and `R`,
  and a `py3Dmol` 3D view coloured by RDC sign and magnitude.
- **Virtual NMR Spectrometer — Shift Predictor Comparison** (cells 15–16): Side-by-side
  HSQC scatter plots (empirical vs SHIFTX2), per-residue Δδ(¹H) bar chart, and a
  summary statistics table with literature RMSD benchmarks. Graceful fallback when
  SHIFTX2 is not installed.

### Fixed

- **`synth_pdb/physics.py` — `EnergyMinimizer`**: Eliminated a spurious
  `WARNING: Forcefield does not support implicitSolvent` log message that fired on
  every run. Root cause: the OBC2 implicit-solvent XML was correctly loaded at
  construction time, but `_create_system_robust` also passed `implicitSolvent=app.OBC2`
  as a `createSystem()` kwarg — which modern OpenMM rejects as unused. Fix: clear
  `self.implicit_solvent_enum` after the XML is appended so the kwarg path is never
  exercised.
- **`synth_pdb/relaxation.py` (via `synth-nmr>=0.7.2`)**: Heteronuclear NOE values
  were identical for every residue (a flat horizontal line) because S² cancelled
  exactly in the ratio cross-relaxation/R₁ when `tau_f=0`. Fix in `synth-nmr 0.7.2`:
  a per-residue fast internal motion timescale `tau_f = (1−S²)×500 ps + 50 ps` now
  breaks the cancellation. Flexible termini correctly give low/negative HetNOE; rigid
  helices give HetNOE ≈ 0.5–0.8. Ref: Lipari & Szabo (1982) *J Am Chem Soc* 104:4546.
- **`virtual_nmr_spectrometer.ipynb` Colab setup**: Added explicit
  `pip install synth-nmr>=0.7.2` to the setup cell (was silently skipped because
  `synth-pdb` was installed with `--no-deps`), fixing a `ModuleNotFoundError: No module named 'synth_nmr'` crash on every fresh Colab runtime.
- **`virtual_nmr_spectrometer.ipynb` Neural Shift cell**: Added a `torch_geometric`
  availability check with a clear install hint (`pip install synth-nmr[ml]`). Previously
  the cell crashed with `ImportError: torch_geometric is required` when the ML extras
  were absent (the default in Colab).

### Changed

- **Dependency**: Tightened `synth-nmr` lower bound from `>=0.6.1` to `>=0.7.2` to
  ensure the HetNOE bug fix and all NMR accuracy improvements are always present.

---

## [1.20.0] - 2026-02-21


### Changed
- **Numpy Compatibility**: Relaxed numpy dependency pin to `<3.0.0` to resolve binary incompatibility errors (`numpy.dtype size changed`) in Google Colab and other environments using `numpy 2.x`.
- **Dependency Update**: Bumped `synth-nmr` dependency to `>=0.6.1` to incorporate upstream numpy compatibility fixes.

---

## [1.19.1] - 2026-02-19

### Fixed
- **PLM Tutorial Bug**: Fixed a `TypeError` in `examples/ml_integration/plm_embeddings.ipynb` where an obsolete `ss_type` argument was used instead of `conformation` for `generate_pdb_content()`.

### Changed
- **Educational Enhancements**: Significantly expanded the PLM tutorial notebook (`plm_embeddings.ipynb`) with plain-language explanations of Protein Language Models, embeddings, similarity metrics, and UMAP clustering for chemists and biologists without machine learning backgrounds.

---

## [1.19.0] - 2026-02-19

### Added
- **PLM Embeddings**: Integrated ESM-2 protein language model support via `synth_pdb.quality.plm`. Generates per-residue and pooled embeddings from generated structures, enabling zero-shot quality scoring and downstream ML tasks.
- **PLM Tutorial**: Added `examples/ml_integration/plm_embeddings.ipynb` Colab-compatible notebook demonstrating ESM-2 embedding extraction and visualization.
- New optional dependency group `[plm]` (`torch>=2.0.0`, `transformers>=4.30.0`).

---

## [1.18.0] - 2026-02-19

### Added
- **GNN Quality Scorer**: New `synth_pdb.quality.gnn` module with a Graph Neural Network model for protein structure quality assessment. Nodes represent residues; edges encode sequence proximity and spatial contacts.
- **GNN Training Script**: `scripts/train_gnn_quality.py` for training the GNN on labelled structure datasets.
- **Random Forest Baseline**: Included alongside GNN as an interpretable quality-filter baseline (`synth_pdb.quality.rf_model`).
- New optional dependency group `[gnn]` (`torch>=2.0.0`, `torch_geometric>=2.4.0`, `scikit-learn`, `joblib`).

### Changed
- `[ai]` optional-dependency group now covers the Random Forest model; `[gnn]` covers the full GNN stack.

---

## [1.17.0] - 2026-02-11

### Changed
- **NMR Package Integration**: NMR functionality now provided by the [`synth-nmr`](https://github.com/elkins/synth-nmr) package
- Maintained 100% backward compatibility via compatibility shims
- All existing code continues to work without changes

### Added
- Dependency on `synth-nmr>=0.1.0`

### Removed
- ~1,200 lines of duplicate NMR code (now imported from synth-nmr)

## [1.15.0] - 2026-02-02
### Added
- **ML Handover Notebooks**: Added zero-copy handover examples for **JAX**, **MLX**, and **PyTorch** in `examples/ml_loading/`.
- **Vectorized Batch Generation**: Exposed `BatchedGenerator` and `BatchedPeptide` via `synth_pdb.generator` for high-performance AI training pipelines.
- **Salt Bridge Consolidation**: Unified salt bridge force parameters to prevent global parameter conflicts in complex structures.

### Fixed
- **Cyclic Peptide Physics**: Refined covalent ring closure using a surgical linear-to-cyclic conversion strategy, bypassing OpenMM template matching limitations.
- **Physics Preprocessing**: Resolved an `UnboundLocalError` in the simulation engine that caused crashes in specific edge-case topologies.
- **Notebook Robustness**: Added graceful dependency checks and precision-safe assertions (`assert_allclose`) to ML handover notebooks.
- **Test Stability**: Suppressed verbose Numba debug logging and fixed mock assertion failures in the physics test suite.

## [1.14.0] - 2026-01-31
### Added
- **D-Amino Acid Support**: Support for generating and validating peptides with D-amino acids using the `D-` prefix in sequences.
- **PDB Compatibility**: Automatic conversion of D-amino acids to standard 3-letter codes (e.g., `DAL`, `DPH`).
- **Educational Enhancements**: Detailed comments explaining chiral mirroring and stereochemistry.
- **New Tests**: Comprehensive TDD suite for D-amino acid generation and validation.


## [1.13.1] - 2026-01-30

### Added
- **EGF Generation Example**: Added a new example script `examples/generate_egf.py` demonstrating the generation of a complex 53-residue protein with disarmament minimization and synthetic NMR data.

### Fixed
- **Validator Stability**: Fixed a critical `TypeError` in `validator.py` where terminal caps or incomplete backbone atoms could cause a crash during bond angle validation.
- **Regression Testing**: Added automated regression tests for the validator crash to prevent future regressions.

## [1.13.0] - 2026-01-30

### Added
- **Cyclic Peptide Support**: Implemented head-to-tail macrocyclization with automated terminal atom removal (OXT/H1-3) and physics-based bond closure.
- **Numba JIT Acceleration**: Integrated `@njit` compilation for NeRF geometry engines, Lipari-Szabo spectral density, and Ring Current calculations, achieving **50-100x speedups**.
- **Visual Connectivity**: Automated `CONECT` record generation for cyclic bonds and disulfide bridges to ensure seamless representation in the 3D viewer.
- **Educational References**: Added seminal scientific citations for macrocyclization (Horton, Craik) and deep-dive biophysical commentary to the codebase and README.

### Fixed
- **Proline Minimization**: Resolved a bug where Proline residues in cyclic peptides caused OpenMM template errors by stripping illegal amide hydrogens.
- **Metadata Persistence**: Fixed an issue where PTM residue names (SEP, TPO, PTR) were lost during the minimization-to-assembly pipeline.

## [1.12.0] - 2026-01-29

### Added
- **Beta-Turn Geometries**: Implemented physics-based construction for Type I, II, I', II', and VIII beta-turns. Added `--structure` CLI argument (e.g., `'3-6:typeII'`) for precise loop modeling.
- **J-Coupling Prediction**: Added generation of $^3J_{H_NH_\alpha}$ scalar couplings using the Karplus equation ($A \cos^2\phi + B \cos\phi + C$). Output available via `main.py` (CSV export).
- **Cis-Proline Isomerization**: Added `--cis-proline-frequency` to simulate biologically realistic non-canonical conformations (~5% frequency).
- **Post-Translational Modifications (PTMs)**: Added `--phosphorylation-rate` to simulate Ser/Thr/Tyr phosphorylation, converting residues to SEP/TPO/PTR for downstream MD/NMR analysis.
- **Performance**: Vectorized geometry kernels and improved OpenMM platform selection (CUDA/Metal preference with CPU fallback).

### Fixed
- **CLI Regressions**: Fixed `AttributeError` caused by missing CLI arguments for new biophysics features.
- **Variable Scoping**: Resolved `NameError` in `generator.py` related to rotamer selection aliases.
## [1.11.0] - 2026-01-29

### Added
- **Pre-Proline Backbone Realism**: Implemented specific conformational sampling for residues preceding Proline (favoring Extended/Beta, restricting Alpha). This significantly reduces steric clashes.
- **Biophysical Efficiency**: Validated that improving backbone realism reduces energy minimization time by **>60%** (2.42s -> 0.91s) by providing physically sound starting structures.
- **Advanced Chemical Shifts**: Added **Ring Current Effects** (Haigh-Mallion point-dipole model) to chemical shift prediction. Protons above aromatic rings are now correctly shielded, and in-plane protons deshielded.
- **SASA-Modulated Relaxation**: Implemented Solvent Accessible Surface Area (SASA) calculation to modulate Order Parameters ($S^2$). Buried residues are now modeled as more rigid than exposed ones.
- **SSBOND Robustness**: Enhanced disulfide bond detection with strict 1-to-1 pairing logic and a defined capture radius (8.0 Å) to prevent multi-bond artifacts in dense structures.

### Fixed
- **SSBOND Regression**: Fixed an issue where single Cysteines could form multiple disulfide bonds.
- **SASA Calculations**: Added robust handling for `NaN` values in SASA calculation for small/mock structures.

## [1.10.0] - 2026-01-28

### Added
- **Full Rotamer Library**: Expanded backbone-dependent rotamer library to support **All 20 Standard Amino Acids** (previously limited). Includes charged (ARG, LYS, GLU, ASP) and aromatic residues with biophysically accurate probabilities.
- **Side-Chain Validation**: Implemented `validate_side_chain_rotamers()` in `PDBValidator`. It now checks if generated Chi1/Chi2 angles conform to the library distributions (with configurable tolerance).
- **Chirality Validation**: Added `validate_chirality()` to ensure L-amino acid stereochemistry (checking improper dihedrals).
- **Validation Integration**: Updated CLI (`main.py`) to run the full suite of validation checks (including rotamers and chirality) whenever `--validate`, `--best-of-N`, or `--guarantee-valid` is used.
- **Educational Notes**: Added extensive comments explaining Rotamer libraries, Staggered conformations, and Validation logic.

### Changed
- **CLI Robustness**: Refactored `main.py` validation calls to use `validator.validate_all()`, ensuring no checks are silently skipped in the future.
- **Tests**: Replaced incomplete mocks with robust TDD cases for rotamer violations.
- **Project Config**: Updated `pyproject.toml` to fix `setuptools` deprecation warnings (retaining backward compatibility).

### Fixed
- **Missing Validation**: Fixed an issue where `main.py` was selectively running only some validation checks, ignoring newly added ones.

## [1.9.0] - 2026-01-27

### Added
- **Feature**: Metal Ion Coordination (Zinc detection and injection).
- **Feature**: Disulfide Bond detection (SSBOND records).
- **Feature**: Salt Bridge stabilization in Energy Minimization.

## [1.8.0] - 2026-01-20

### Added
- **Feature**: NEF (NMR Exchange Format) IO support.
- **Feature**: Chemical Shift Prediction (SPARTA+ style logic).
