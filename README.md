# Molecular dynamics inputs for plagioclase under shock compression

LAMMPS input files and starting structures used to study albite, anorthite, and labradorite under shock compression and melt-quench conditions.

## Included files

- `Hugoniostat_albite.in`, `Hugoniostat_anorthite.in`, and `Hugoniostat_labradorite.in`: Hugoniostat simulation inputs.
- `melt_quench.in`: albite melt-quench input.
- `albite-data101`, `data-anorthite`, and `data-labradorite`: starting LAMMPS data files.

## Requirements

The inputs require a LAMMPS build with `nphug` and `nb3b/screened` support. They also require the BMP potential files below, which are not included in this repository:

- `potential/Table_PMMCS-Si-O.dat`
- `potential/Table_PMMCS-O-O.dat`
- `potential/Table_PMMCS-Na-O.dat`
- `potential/Table_PMMCS-Ca-O.dat` (for anorthite and labradorite)
- `potential/Table_PMMCS-Al-O.dat`
- `potential/BMP.nb3b.shrm`

Obtain the potential files under their applicable terms, place them in `potential/`, then create an output directory and run an input, for example:

```sh
mkdir -p outputs
lmp -in Hugoniostat_albite.in
```

The scripts retain their original run lengths and may require substantial compute resources. Output files are written below `outputs/` and are excluded from version control.

## Citation

If you use this repository, cite the Zenodo DOI associated with the release you used.
