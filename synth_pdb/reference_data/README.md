# Reference data

## top8000.npz

Ramachandran and rotamer percentile contour grids from the **Top8000** dataset,
used by `synth_pdb.top8000` and the validator's Ramachandran and rotamer checks.

- **Source:** Richardson Lab, Duke University,
  <https://github.com/rlabduke/reference_data>, directory `Top8000/`
  (`Top8000_ramachandran_pct_contour_grids` and `Top8000_rotamer_pct_contour_grids`),
  commit `7b0c33dd2885380f44c49ede639d84d5e87abad9`.
- **Licence:** Creative Commons Attribution 4.0 International (CC BY 4.0),
  <https://creativecommons.org/licenses/by/4.0/>.
- **Changes:** the text grids were converted to float16 NumPy arrays (one per
  grid, with its axis bounds) by `scripts/build_top8000_grids.py`. Values are
  otherwise unchanged.

If you use these checks in published work, please credit the Richardson Lab and
cite:

- Williams CJ, Headd JJ, Moriarty NW, et al. (2018). MolProbity: More and better
  reference data for improved all-atom structure validation. *Protein Science*
  27:293–315.
- Hintze BJ, Lewis SM, Richardson JS, Richardson DC (2016). MolProbity's ultimate
  rotamer-library distributions for model validation. *Proteins* 84:1177–1189.
