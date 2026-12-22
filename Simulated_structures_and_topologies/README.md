# Rab24 structure modelling and GTP topology generation

This directory documents the preparation of the starting structures and ligand parameters used in the Rab24-Mg²⁺GTP simulations: the homology model of Rab24 in its GTP-bound conformation, and the GTP topology in GROMACS format.

## 1. Homology modelling of Rab24

The GTP-bound conformation of Rab24 was built by homology modelling, using the structure of human Rab5a in complex with Mg²⁺ and a non-hydrolysable GTP analogue (PDB ID: [1R2Q](https://pubmed.ncbi.nlm.nih.gov/14684892/)) as the template.

## 2. GTP parameters and topology

The GTP topology was generated separately in AMBER format and then converted to GROMACS format.

### 2.1 Parameter files

`GTP.prep` and `phos.frcmod` are downloaded from the [AMBER Parameter Database][apd] maintained by the Bryce group, where they are listed under *Cofactors* as "GTP (revised phosphate parameters)". These are the revised polyphosphate parameters of [Meagher, Redman and Carlson](https://pubmed.ncbi.nlm.nih.gov/12759902/), which extend the AMBER force field to polyphosphorylated molecules such as GTP.

### 2.2 AMBER topology with `tleap`

```bash
tleap -f oldff/leaprc.ff99SB
```

Then, at the `tleap` prompt:

```
loadamberprep GTP.prep
loadamberparams phos.frcmod
list
saveamberparm gtp GTP.prmtop GTP.inpcrd
savepdb gtp GTP-prepfile.pdb
quit
```

This produces:

| File | Contents |
|---|---|
| `GTP.prmtop` | AMBER topology and parameters for GTP |
| `GTP.inpcrd` | AMBER coordinates for GTP |
| `GTP-prepfile.pdb` | GTP coordinates in PDB format, with the atom naming used by `GTP.prep` |

The `list` command is only a check: it prints the units currently loaded, so that `gtp` can be confirmed before saving.

### 2.3 Conversion to GROMACS format

```bash
acpype -p GTP.prmtop -x GTP.inpcrd -b GTP
```

[ACPYPE](https://link.springer.com/article/10.1186/1756-0500-5-367) writes a `GTP.amb2gmx/` directory containing the GROMACS topology (`.itp`/`.top`) and coordinate (`.gro`) files for GTP. These are then combined with the Rab24 protein topology.
