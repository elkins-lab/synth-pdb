"""synth-pdb in the browser: generate, validate and download synthetic structures.

Run locally from the repository root:

    pip install -r demo/requirements.txt
    streamlit run demo/streamlit_app.py

To host it, point Streamlit Community Cloud (or a Hugging Face Space using the
Streamlit SDK) at ``demo/streamlit_app.py``; ``demo/requirements.txt`` lists what
it needs. See docs/getting-started/web-demo.md.

Every control maps to a real option of synth-pdb's generator, and the app shows
the matching ``synth-pdb`` command, so any result can be reproduced from the
terminal with the same seed.
"""

from __future__ import annotations

import csv
import io
import importlib.util
import os
import shlex
import tempfile
from dataclasses import asdict, dataclass
from importlib.metadata import PackageNotFoundError, version
from typing import Any

import streamlit as st
import streamlit.components.v1 as components

try:
    __version__ = version("synth-pdb")
except PackageNotFoundError:
    __version__ = "unknown"

# OpenMM is optional: without it, energy minimization and cyclic peptides
# (which need minimization to close the ring) are switched off.
HAS_OPENMM = importlib.util.find_spec("openmm") is not None

CONFORMATIONS = ["alpha", "beta", "ppii", "extended", "random"]
DEFAULT_SEQUENCE = "MREIILLVATDHYNLTNLYSLLKHYRIPLVVHVSDIKEIR"
MAX_RESIDUES = 200  # keeps a shared host responsive


@dataclass(frozen=True)
class Settings:
    """One generation request; also the cache key."""

    sequence: str
    conformation: str = "alpha"
    structure: str = ""
    seed: int = 42
    drift: float = 0.0
    optimize: bool = False
    minimize: bool = False
    cyclic: bool = False
    cap_termini: bool = False
    ph: float = 7.4

    def cli_command(self) -> str:
        """The synth-pdb command that produces the same structure."""
        args = ["synth-pdb", "--sequence", self.sequence, "--conformation", self.conformation]
        if self.structure:
            args += ["--structure", self.structure]
        args += ["--seed", str(self.seed)]
        if self.drift:
            args += ["--drift", f"{self.drift:g}"]
        if self.optimize:
            args.append("--optimize")
        if self.cyclic:
            args.append("--cyclic")
        elif self.minimize:
            args.append("--minimize")
        if self.cap_termini and not self.cyclic:
            args.append("--cap-termini")
        if self.ph != 7.4:
            args += ["--ph", f"{self.ph:g}"]
        args += ["--validate", "--output", "structure.pdb"]
        return shlex.join(args)


# Stress tests: inputs at the edge of what the generator handles, with what each probes.
STRESS_TESTS: dict[str, tuple[Settings, str]] = {
    "Tryptophan helix with 180° drift": (
        Settings(sequence="W" * 20, drift=180.0, seed=1),
        "Twenty bulky side chains on a backbone with maximal torsion noise. Expect "
        "Ramachandran outliers and close contacts: the validator should flag them.",
    ),
    "Polyproline forced into a helix": (
        Settings(sequence="P" * 20, conformation="alpha", seed=1),
        "Proline can't donate a backbone hydrogen bond and kinks helices, so an "
        "all-proline α-helix is strained by construction. Look at the close-contact notes.",
    ),
    "D-amino acid peptide": (
        Settings(
            sequence="D-ALA-D-TRP-D-HIS-D-PRO-D-PHE-D-LEU-D-ILE-D-VAL-D-MET-D-CYS",
            conformation="random",
            seed=1,
        ),
        "Mirror-image residues, written in three-letter codes. The backbone is built "
        "with inverted chirality; L-based statistics see it as unusual.",
    ),
    "Cyclic alanine 20-mer": (
        Settings(sequence="A" * 20, cyclic=True, seed=1),
        "Head-to-tail ring closure by energy minimization. Needs OpenMM.",
    ),
}


@st.cache_data(show_spinner=False, max_entries=64)
def generate(settings_dict: dict[str, Any]) -> str:
    """Build a structure. Seeded, so identical settings give identical output."""
    from synth_pdb.generator import generate_pdb_content

    s = Settings(**settings_dict)
    pdb = generate_pdb_content(
        sequence_str=s.sequence,
        conformation=s.conformation,
        structure=s.structure or None,
        seed=s.seed,
        drift=s.drift,
        optimize_sidechains=s.optimize,
        minimize_energy=s.minimize or s.cyclic,
        cyclic=s.cyclic,
        cap_termini=s.cap_termini and not s.cyclic,
        ph=s.ph,
    )
    return str(pdb)


@st.cache_data(show_spinner=False, max_entries=64)
def validate(pdb: str) -> dict[str, Any]:
    """Run the validator and collect what the page shows."""
    from synth_pdb.validator import PDBValidator

    validator = PDBValidator(pdb)
    validator.validate_all()
    rama = validator.get_ramachandran_statistics()
    rotamers = validator.get_rotamer_quality_report()
    return {
        "violations": list(validator.get_violations()),
        "warnings": list(validator.get_warnings()),
        "rama_favored_pct": rama["favored_pct"],
        "rama_outlier_pct": rama["outlier_pct"],
        "rotamer_outlier_pct": rotamers["outlier_pct"],
    }


@st.cache_data(show_spinner=False, max_entries=32)
def chemical_shift_csv(pdb: str) -> tuple[str, int]:
    """Predicted backbone chemical shifts as CSV text, and the number of rows."""
    import biotite.structure.io.pdb as biotite_pdb

    from synth_pdb.chemical_shifts import predict_chemical_shifts

    atoms = biotite_pdb.PDBFile.read(io.StringIO(pdb)).get_structure(model=1)
    shifts = predict_chemical_shifts(atoms)
    names = {
        (str(chain), int(res_id)): str(res_name)
        for chain, res_id, res_name in zip(atoms.chain_id, atoms.res_id, atoms.res_name)
    }
    nuclei = ["N", "H", "CA", "HA", "CB", "C"]
    out = io.StringIO()
    writer = csv.writer(out)
    writer.writerow(["chain", "residue", "name", *nuclei])
    rows = 0
    for chain, residues in shifts.items():
        for res_id, values in sorted(residues.items()):
            writer.writerow(
                [
                    chain,
                    int(res_id),
                    names.get((str(chain), int(res_id)), ""),
                    *(f"{values[n]:.3f}" if n in values else "" for n in nuclei),
                ]
            )
            rows += 1
    return out.getvalue(), rows


@st.cache_data(show_spinner=False, max_entries=32)
def noe_nef(pdb: str, sequence: str, cutoff: float) -> tuple[str, int]:
    """Synthetic NOE distance restraints as NEF text, and how many there are."""
    import biotite.structure.io.pdb as biotite_pdb

    from synth_pdb.nef_io import write_nef_file
    from synth_pdb.nmr import calculate_synthetic_noes

    atoms = biotite_pdb.PDBFile.read(io.StringIO(pdb)).get_structure(model=1)
    restraints = calculate_synthetic_noes(atoms, cutoff=cutoff)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "restraints.nef")
        write_nef_file(path, sequence, restraints)
        with open(path) as handle:
            return handle.read(), len(restraints)


def one_letter_sequence(pdb: str) -> str:
    """The sequence of the first model in one-letter code (unknown residues as X)."""
    from biotite.sequence import ProteinSequence

    seen: list[tuple[str, int, str]] = []
    for line in pdb.splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("ATOM"):
            key = (line[21], int(line[22:26]), line[17:20].strip())
            if not seen or seen[-1] != key:
                seen.append(key)
    letters = []
    for _, _, name in seen:
        try:
            letters.append(ProteinSequence.convert_letter_3to1(name))
        except KeyError:
            letters.append("X")
    return "".join(letters)


def run(settings: Settings) -> bool:
    """Generate and validate, storing the result for every tab to show.

    Returns False, after showing the error, if generation failed.
    """
    try:
        with st.spinner("Building structure..."):
            pdb = generate(asdict(settings))
            report = validate(pdb)
    except Exception as error:  # show any generator error in the page
        st.error(f"Generation failed: {error}")
        return False
    st.session_state.result = {"settings": settings, "pdb": pdb, "report": report}
    return True


def show_result(key: str) -> None:
    """Viewer, downloads, reproduction command and validation summary.

    ``key`` keeps widget ids unique when two tabs show the same result.
    """
    result = st.session_state.get("result")
    if not result:
        st.info("Choose settings and press **Generate** to build a structure.")
        return

    settings: Settings = result["settings"]
    pdb: str = result["pdb"]
    report: dict[str, Any] = result["report"]

    from synth_pdb.viewer import _create_3dmol_html

    style = "cartoon" if settings.drift < 45 else "stick"
    components.html(
        _create_3dmol_html(pdb, "structure.pdb", style=style, color="spectrum"),
        height=480,
    )
    st.download_button(
        "Download PDB", pdb, "structure.pdb", mime="chemical/x-pdb", key=f"{key}-pdb"
    )

    st.markdown("**Reproduce from the command line**")
    st.code(settings.cli_command(), language="bash")

    st.subheader("Validation")
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Violations", len(report["violations"]))
    m2.metric("Notes", len(report["warnings"]))
    m3.metric("Ramachandran favored", f"{report['rama_favored_pct']:.1f}%")
    m4.metric("Rotamer outliers", f"{report['rotamer_outlier_pct']:.1f}%")
    if report["violations"]:
        st.error(f"{len(report['violations'])} validation violation(s).")
        with st.expander("Violations"):
            for item in report["violations"]:
                st.write(f"- {item}")
    else:
        st.success("No validation violations.")
    if report["warnings"]:
        with st.expander(f"Notes ({len(report['warnings'])})"):
            st.caption(
                "Notes don't fail validation: close contacts and sequence observations. "
                "See the validation guide for what each check means."
            )
            for item in report["warnings"]:
                st.write(f"- {item}")


# --- Page -------------------------------------------------------------------

st.set_page_config(page_title="synth-pdb demo", page_icon="🧬", layout="wide")
st.title("synth-pdb")
st.markdown(
    "Reproducible synthetic protein structures, plus matching NMR data. "
    "[Documentation](https://elkins-lab.github.io/synth-pdb/) · "
    "[GitHub](https://github.com/elkins-lab/synth-pdb) · `pip install synth-pdb`"
)

tab_generate, tab_nmr, tab_stress = st.tabs(["Generate", "NMR data", "Stress tests"])

with tab_generate:
    col_input, col_view = st.columns([1, 2])
    with col_input:
        sequence = st.text_area(
            "Sequence",
            value=DEFAULT_SEQUENCE,
            help="One-letter codes; separate chains with ':'. Three-letter codes such as "
            "'D-ALA-GLY' are also accepted.",
            height=100,
        ).strip()
        conformation = st.selectbox("Conformation", CONFORMATIONS)
        structure = st.text_input(
            "Per-region structure (optional)",
            placeholder="1-10:alpha,11-14:typeI,15-20:beta",
            help="Overrides the conformation for the listed residue ranges.",
        ).strip()
        seed = int(
            st.number_input(
                "Seed",
                value=42,
                min_value=0,
                max_value=2**31 - 1,
                step=1,
                help="The same seed and settings always give the same structure.",
            )
        )
        drift = st.slider("Torsion drift (degrees)", 0, 180, 0, help="Random noise added to φ/ψ.")
        with st.expander("More options"):
            optimize = st.checkbox(
                "Optimize side chains", help="Repack side chains to reduce clashes."
            )
            minimize = st.checkbox(
                "Energy minimization (OpenMM)",
                disabled=not HAS_OPENMM,
                help="Relax the structure with the AMBER force field. Seeded runs are "
                "reproducible but take tens of seconds."
                if HAS_OPENMM
                else "Needs OpenMM, which isn't installed here.",
            )
            cyclic = st.checkbox(
                "Cyclic (head-to-tail)",
                disabled=not HAS_OPENMM,
                help="Closes the ring by energy minimization, so it needs OpenMM.",
            )
            cap_termini = st.checkbox("Cap termini (ACE/NME)", disabled=cyclic)
            ph = st.number_input("pH", value=7.4, min_value=0.0, max_value=14.0, step=0.1)

        residue_count = len(sequence.replace(":", "")) if "-" not in sequence else 0
        too_long = residue_count > MAX_RESIDUES
        if too_long:
            st.warning(
                f"This demo is limited to {MAX_RESIDUES} residues; run synth-pdb locally "
                "for larger structures."
            )
        if st.button("Generate", type="primary", disabled=too_long or not sequence):
            run(
                Settings(
                    sequence=sequence,
                    conformation=conformation,
                    structure=structure,
                    seed=seed,
                    drift=float(drift),
                    optimize=optimize,
                    minimize=minimize,
                    cyclic=cyclic,
                    cap_termini=cap_termini,
                    ph=float(ph),
                )
            )
    with col_view:
        show_result("generate")

with tab_nmr:
    result = st.session_state.get("result")
    if not result:
        st.info("Generate a structure first; the NMR data is computed from it.")
    else:
        pdb = result["pdb"]
        left, right = st.columns(2)
        with left:
            st.subheader("Chemical shifts")
            st.caption("Predicted backbone and Cβ shifts (ppm) for the current structure.")
            shift_csv, shift_rows = chemical_shift_csv(pdb)
            st.dataframe(list(csv.DictReader(io.StringIO(shift_csv))), height=320)
            st.download_button(
                f"Download shifts CSV ({shift_rows} residues)",
                shift_csv,
                "chemical_shifts.csv",
                mime="text/csv",
            )
        with right:
            st.subheader("NOE distance restraints")
            cutoff = st.slider(
                "Proton-pair cutoff (Å)",
                3.0,
                6.0,
                5.0,
                0.5,
                help="Every proton pair closer than this becomes a restraint.",
            )
            nef_text, restraint_count = noe_nef(pdb, one_letter_sequence(pdb), cutoff)
            st.metric("Restraints", restraint_count)
            st.download_button("Download NEF file", nef_text, "restraints.nef", mime="text/plain")
            st.caption(
                "NEF (NMR Exchange Format) is read by CYANA, XPLOR-NIH, ARIA and CcpNmr. "
                "From the command line: add `--gen-nef --noe-cutoff` to the command shown "
                "in the Generate tab."
            )

with tab_stress:
    st.markdown(
        "Inputs at the edge of what the generator handles. Use them to see what the "
        "validator catches, or as hard cases for your own tools."
    )
    choice = st.selectbox("Stress test", list(STRESS_TESTS))
    stress_settings, description = STRESS_TESTS[choice]
    st.write(description)
    needs_openmm = stress_settings.cyclic or stress_settings.minimize
    if needs_openmm and not HAS_OPENMM:
        st.warning("This test needs OpenMM, which isn't installed here.")
    if st.button("Run stress test", disabled=needs_openmm and not HAS_OPENMM) and run(
        stress_settings
    ):
        # The Generate and NMR tabs were drawn earlier in this pass with the
        # previous structure; redraw so every tab shows the new one.
        st.rerun()
    # Compare field values: each rerun redefines Settings, so a stored instance
    # never equals a new one by class.
    shown = st.session_state.get("result")
    if shown and asdict(shown["settings"]) == asdict(stress_settings):
        show_result("stress")

st.divider()
st.caption(f"synth-pdb {__version__} · MIT licence")
