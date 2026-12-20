#!/bin/bash -l
module load gcc/13.1.0  openmpi/4.1.5
module load gromacs/2025.1
export GMXLIB=/path/to/pmx/src/pmx/data/mutff
conda activate py3.8

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

set -e

WorkDir=/path/to/working/directory/GTPBound
InputProteinStrct=/path/to/input/protein/structure/Rab24.pdb
IonCoord=/path/to/ion/coordinate/Mg2+.pdb
Ion=MG
LIGStrct=/path/to/ligand/structure/GTP.pdb
LIGTop=/path/to/ligand/topology/GTP_GMX.itp
LIG=GTP
GMX=gmx_2025

# Generating leptin hybrid structure containing both the wild-type and mutant amino acids simultaneously
mkdir $WorkDir/Mut_coordinate_topology
mkdir $WorkDir/Mut_coordinate_topology/PDB2GMX
cd $WorkDir/Mut_coordinate_topology/PDB2GMX

$GMX pdb2gmx -f $InputProteinStrct -o $WorkDir/Mut_coordinate_topology/PDB2GMX/protein_pdb2gmx.pdb -p $WorkDir/Mut_coordinate_topology/PDB2GMX/topol.top -ff amber99sb-star-ildn-mut -water none -ignh

# Hybrid topology
mkdir $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol
cd $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol

python3 /path/to/pmx/src/pmx/scripts/mutate.py -f $WorkDir/Mut_coordinate_topology/PDB2GMX/protein_pdb2gmx.pdb -o $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/mut.pdb -ff amber99sb-star-ildn-mut <<EOF
38
Pro
n
EOF


$GMX pdb2gmx -f $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/mut.pdb -o $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/mut_pdb2gmx.pdb -ff amber99sb-star-ildn-mut -water tip3p -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/topol.top -i $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/posre.itp

python3 /path/to/pmx/src/pmx/scripts/generate_hybrid_topology.py -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/topol.top -o $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/hybrid.top -ff amber99sb-star-ildn-mut


# Create the structure and topology for protein-ligand complex
# Grep Protein LIG assembly
grep -h ATOM $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/mut_pdb2gmx.pdb $LIGStrct >| $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/Protein_Lig_complex.pdb

cat $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/Protein_Lig_complex.pdb $IonCoord > $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/Protein_Lig_ion_complex.pdb

cat $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/hybrid.top | sed "/forcefield\.itp\"/a\#include \"$LIGTop\"" >| $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top

echo "$LIG 1" >> $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top
echo "$Ion 1" >> $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top


# Generate simulation box 
mkdir $WorkDir/Mut_coordinate_topology/solvation
cd $WorkDir/Mut_coordinate_topology/solvation

$GMX editconf -f $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/Protein_Lig_ion_complex.pdb -o $WorkDir/Mut_coordinate_topology/solvation/box.pdb -bt dodecahedron -d 2.0 -c

$GMX solvate -cp $WorkDir/Mut_coordinate_topology/solvation/box.pdb -cs spc216.gro -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top -o $WorkDir/Mut_coordinate_topology/solvation/solv.pdb

# Neutralization
echo "; ===================
; MDP just for genion
; ===================

integrator               = steep
tinit                    = 0
dt                       = 0.001
nsteps                   = 100
emtol                    = 0.00001
emstep                   = 0.1
nstcgsteep               = 1000
" > $WorkDir/Mut_coordinate_topology/solvation/ions.mdp

$GMX grompp -f $WorkDir/Mut_coordinate_topology/solvation/ions.mdp -c $WorkDir/Mut_coordinate_topology/solvation/solv.pdb -r $WorkDir/Mut_coordinate_topology/solvation/solv.pdb -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top -o $WorkDir/Mut_coordinate_topology/solvation/tpr.tpr 

echo "SOL" | $GMX genion -s $WorkDir/Mut_coordinate_topology/solvation/tpr.tpr -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top -o $WorkDir/Mut_coordinate_topology/solvation/solv_ions.pdb -conc 0.15 -pname NA -nname CL -neutral


# Create LIG and Ion restraint
mkdir $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint
cd $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint

# LIG restraint
$GMX make_ndx -f $LIGStrct -o $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint/index_LIG.ndx <<EOF
0 & ! a H*
q
EOF

echo 'System_&_!H*' | $GMX genrestr -f $LIGStrct -n $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint/index_LIG.ndx -o $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint/posre_LIG.itp -fc 1000 1000 1000

# Edit system.top file
sed -i "\|#include \"$LIGTop\"|a\ \n; Ligand position restraints\n#ifdef POSRES\n#include \"$WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint/posre_LIG.itp\"\n#endif" $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top

# Mg2+ restraint
$GMX make_ndx -f $IonCoord -o $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint/index_Ion.ndx <<EOF
q
EOF

echo 'System' | $GMX genrestr -f $IonCoord -n $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint/index_Ion.ndx -o $WorkDir/Mut_coordinate_topology/LIG_Ion_Restraint/posre_Ion.itp -fc 1000 1000 1000


# Edit system.top file
sed -i '/^#include "\/.*amber99sb-star-ildn-mut\.ff\/ions\.itp"$/a \\n; Ion position restraints\n#ifdef POSRES\n#include "'"$WorkDir"'/Mut_coordinate_topology/LIG_Ion_Restraint/posre_Ion.itp"\n#endif' $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top

			#############################################################################
			############################ Mutation Equilibration  ########################
			#############################################################################


mkdir $WorkDir/MutationEquilibration
cd $WorkDir/MutationEquilibration

mkdir $WorkDir/MutationEquilibration/EM
mkdir $WorkDir/MutationEquilibration/EM/StateA
cd $WorkDir/MutationEquilibration/EM/StateA

# Simulated molecules + solvent energy minimization
# StateA (hybrid amino acid is set at wild-type state)

echo ";====================================================
; Energy minimization
;====================================================

; RUN CONTROL & MINIMIZATION
;----------------------------------------------------
define                 = -DFLEXIBLE
integrator             = steep
nsteps                 = 50000
emtol                  = 100
emstep                 = 0.01
nstcomm                = 100

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0          ; don't save coordinates to .trr
nstvout                = 0          ; don't save velocities to .trr
nstfout                = 0          ; don't save forces to .trr

nstxout-compressed     = 1000       ; xtc trajectory output every 1000 steps
compressed-x-precision = 1000
nstlog                 = 1000       ; update log file every 1000 steps
nstenergy              = 1000       ; save energies every 1000 steps
nstcalcenergy          = 100

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme          = Verlet
ns-type                = grid
nstlist                = 1
rlist                  = 1.0

; BONDS
;----------------------------------------------------
constraints            = h-bonds

; ELECTROSTATICS
;----------------------------------------------------
coulombtype            = PME
coulomb-modifier       = Potential-shift-Verlet
rcoulomb               = 1.0
pme-order              = 4
fourierspacing         = 0.12
ewald-rtol             = 1e-5

; VDW
;----------------------------------------------------
vdw-type                = Cut-off
vdw-modifier            = Potential-shift-Verlet
verlet-buffer-tolerance = 0.005
rvdw                    = 1.0
DispCorr                = EnerPres

; TEMPERATURE & PRESSURE COUPL
;----------------------------------------------------
Tcoupl              = no
Pcoupl              = no
gen_vel             = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 0     ; stay in state A
" > $WorkDir/MutationEquilibration/EM/StateA/f_enmin.mdp

$GMX grompp -f $WorkDir/MutationEquilibration/EM/StateA/f_enmin.mdp -c $WorkDir/Mut_coordinate_topology/solvation/solv_ions.pdb \
	    -r $WorkDir/Mut_coordinate_topology/solvation/solv_ions.pdb -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
	    -o $WorkDir/MutationEquilibration/EM/StateA/tpr.tpr -maxwarn 1

# StateB (hybrid amino acid is set at mutant state)
mkdir $WorkDir/MutationEquilibration/EM/StateB
cd $WorkDir/MutationEquilibration/EM/StateB
echo ";====================================================
; Energy minimization
;====================================================

; RUN CONTROL & MINIMIZATION
;----------------------------------------------------
define                 = -DFLEXIBLE
integrator             = steep
nsteps                 = 50000
emtol                  = 100
emstep                 = 0.01
nstcomm                = 100

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0          ; don't save coordinates to .trr
nstvout                = 0          ; don't save velocities to .trr
nstfout                = 0          ; don't save forces to .trr

nstxout-compressed     = 1000       ; xtc trajectory output every 1000 steps
compressed-x-precision = 1000
nstlog                 = 1000       ; update log file every 1000 steps
nstenergy              = 1000       ; save energies every 1000 steps
nstcalcenergy          = 100

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme          = Verlet
ns-type                = grid
nstlist                = 1
rlist                  = 1.0

; BONDS
;----------------------------------------------------
constraints            = h-bonds

; ELECTROSTATICS
;----------------------------------------------------
coulombtype            = PME
coulomb-modifier       = Potential-shift-Verlet
rcoulomb               = 1.0
pme-order              = 4
fourierspacing         = 0.12
ewald-rtol             = 1e-5

; VDW
;----------------------------------------------------
vdw-type                = Cut-off
vdw-modifier            = Potential-shift-Verlet
verlet-buffer-tolerance = 0.005
rvdw                    = 1.0
DispCorr                = EnerPres

; TEMPERATURE & PRESSURE COUPL
;----------------------------------------------------
Tcoupl              = no
Pcoupl              = no
gen_vel             = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1     ; start from state B
delta-lambda      = 0     ; stay in state B
" > $WorkDir/MutationEquilibration/EM/StateB/r_enmin.mdp

$GMX grompp -f $WorkDir/MutationEquilibration/EM/StateB/r_enmin.mdp -c $WorkDir/Mut_coordinate_topology/solvation/solv_ions.pdb \
	    -r $WorkDir/Mut_coordinate_topology/solvation/solv_ions.pdb -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
	    -o $WorkDir/MutationEquilibration/EM/StateB/tpr.tpr -maxwarn 1

# Running EM simulations on parallel
cd $WorkDir/MutationEquilibration/EM

srun $GMX mdrun -s tpr.tpr -multidir $WorkDir/MutationEquilibration/EM/State*


# NVT equilibration at 300K
# Simulated molecules + solvent NVT
# StateA (hybrid amino acid is set at wild-type state)
mkdir $WorkDir/MutationEquilibration/Equilibration
mkdir $WorkDir/MutationEquilibration/Equilibration/StateA
cd $WorkDir/MutationEquilibration/Equilibration/StateA

$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateA/tpr.tpr -o $WorkDir/MutationEquilibration/Equilibration/StateA/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF

echo ";====================================================
; Posres equilibration
;====================================================

; RUN CONTROL
;----------------------------------------------------
define       = -DPOSRES      ; use position restraints
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; do not save coordinates to .trr
nstvout                = 0         ; do not save velocities to .trr
nstfout                = 0         ; do not save forces to .trr
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 10000     ; update log file every 20 ps
nstenergy              = 10000     ; save energies every 20 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Berendsen
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 0.5                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = com

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 0     ; stay in state A
" > $WorkDir/MutationEquilibration/Equilibration/StateA/f_npt.mdp

$GMX grompp -f $WorkDir/MutationEquilibration/Equilibration/StateA/f_npt.mdp \
	    -c $WorkDir/MutationEquilibration/EM/StateA/confout.gro \
	    -r $WorkDir/MutationEquilibration/EM/StateA/confout.gro \
	    -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
	    -o $WorkDir/MutationEquilibration/Equilibration/StateA/tpr.tpr \
	    -maxwarn 2

# NVT equilibration at 300K
# Simulated molecules + solvent NVT
# StateB (hybrid amino acid is set at mutant state)
mkdir $WorkDir/MutationEquilibration/Equilibration/StateB
cd $WorkDir/MutationEquilibration/Equilibration/StateB

$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateB/tpr.tpr -o $WorkDir/MutationEquilibration/Equilibration/StateB/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF

echo ";====================================================
; Posres equilibration
;====================================================

; RUN CONTROL
;----------------------------------------------------
define       = -DPOSRES      ; use position restraints
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; do not save coordinates to .trr
nstvout                = 0         ; do not save velocities to .trr
nstfout                = 0         ; do not save forces to .trr
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 10000     ; update log file every 20 ps
nstenergy              = 10000     ; save energies every 20 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Berendsen
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 0.5                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = com

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1     ; start from state B
delta-lambda      = 0     ; stay in state B
" > $WorkDir/MutationEquilibration/Equilibration/StateB/r_npt.mdp

$GMX grompp -f $WorkDir/MutationEquilibration/Equilibration/StateB/r_npt.mdp \
	    -c $WorkDir/MutationEquilibration/EM/StateB/confout.gro \
	    -r $WorkDir/MutationEquilibration/EM/StateB/confout.gro \
	    -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
	    -o $WorkDir/MutationEquilibration/Equilibration/StateB/tpr.tpr \
	    -maxwarn 2


# Running NPT simulations on parallel
cd $WorkDir/MutationEquilibration/Equilibration

srun $GMX mdrun -s tpr.tpr -multidir $WorkDir/MutationEquilibration/Equilibration/State*

# Short equilibration simulation
mkdir $WorkDir/MutationEquilibration/MD
cd $WorkDir/MutationEquilibration/MD

# StateA (hybrid amino acid is set at wild-type state)
mkdir $WorkDir/MutationEquilibration/MD/StateA
cd $WorkDir/MutationEquilibration/MD/StateA

$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateA/tpr.tpr -o $WorkDir/MutationEquilibration/MD/StateA/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF

echo ";====================================================
; Equilibrium Simulations
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 5000000       ; 2 * 5,000,000 fs = 10000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; save coordinates to .trr every 100 ps
nstvout                = 0         ; save velocities to .trr every 100 ps
nstfout                = 0         ; save forces to .trr every 100 ps
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 50000     ; update log file every 100 ps
nstenergy              = 50000     ; save energies every 100 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = yes        ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = no           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 0     ; stay in state A
" > $WorkDir/MutationEquilibration/MD/StateA/f_equil.mdp

$GMX grompp -f $WorkDir/MutationEquilibration/MD/StateA/f_equil.mdp \
	    -c $WorkDir/MutationEquilibration/Equilibration/StateA/confout.gro \
	    -r $WorkDir/MutationEquilibration/Equilibration/StateA/confout.gro \
	    -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
	    -o $WorkDir/MutationEquilibration/MD/StateA/tpr.tpr \
	    -maxwarn 2

# StateB (hybrid amino acid is set at mutant state)
mkdir $WorkDir/MutationEquilibration/MD/StateB
cd $WorkDir/MutationEquilibration/MD/StateB

$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateB/tpr.tpr -o $WorkDir/MutationEquilibration/MD/StateB/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF

echo ";====================================================
; Equilibrium Simulations
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 5000000       ; 2 * 5,000,000 fs = 10000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; save coordinates to .trr every 100 ps
nstvout                = 0         ; save velocities to .trr every 100 ps
nstfout                = 0         ; save forces to .trr every 100 ps
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 50000     ; update log file every 100 ps
nstenergy              = 50000     ; save energies every 100 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = yes        ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = no           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1     ; start from state B
delta-lambda      = 0     ; stay in state B
" > $WorkDir/MutationEquilibration/MD/StateB/r_equil.mdp

$GMX grompp -f $WorkDir/MutationEquilibration/MD/StateB/r_equil.mdp \
	    -c $WorkDir/MutationEquilibration/Equilibration/StateB/confout.gro \
	    -r $WorkDir/MutationEquilibration/Equilibration/StateB/confout.gro \
	    -p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
	    -o $WorkDir/MutationEquilibration/MD/StateB/tpr.tpr \
	    -maxwarn 2

# Running short equilibration simulation on parallel
cd $WorkDir/MutationEquilibration/MD

srun $GMX mdrun -s tpr.tpr -multidir $WorkDir/MutationEquilibration/MD/State*

			#############################################################################
			############################ Equilibrium sampling ###########################
			#############################################################################

# Generating directory for each repetition
mkdir $WorkDir/EquilibriumSimulation
cd $WorkDir/EquilibriumSimulation

for i in 1
do
	mkdir $WorkDir/EquilibriumSimulation/Rep$i
done
	

# NVT equilibration
# Simulated molecules + solvent NVT
# StateA (hybrid amino acid is set at wild-type state)

for i in 1
do
	cd $WorkDir/EquilibriumSimulation/Rep$i
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/Equilibration
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA
	cd $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA
	
	# Make index file for tc-grps
	$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateA/tpr.tpr -o $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF

	echo ";====================================================
; Posres equilibration
;====================================================

; RUN CONTROL
;----------------------------------------------------
define       = -DPOSRES      ; use position restraints
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; do not save coordinates to .trr
nstvout                = 0         ; do not save velocities to .trr
nstfout                = 0         ; do not save forces to .trr
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 10000     ; update log file every 20 ps
nstenergy              = 10000     ; save energies every 20 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 398
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 398
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Berendsen
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 0.5                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = com

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 0     ; stay in state A
" > $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA/f_npt.mdp

	$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA/f_npt.mdp \
		-c $WorkDir/MutationEquilibration/MD/StateA/confout.gro \
		-r $WorkDir/MutationEquilibration/MD/StateA/confout.gro \
		-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
		-o $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA/tpr.tpr \
		-maxwarn 2
	
done


# StateB (hybrid amino acid is set at mutant state)

for i in 1
do
	cd $WorkDir/EquilibriumSimulation/Rep$i
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB
	cd $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB
	
	# Make index file for tc-grps
	$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateB/tpr.tpr -o $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF
	

	echo ";====================================================
; Posres equilibration
;====================================================

; RUN CONTROL
;----------------------------------------------------
define       = -DPOSRES      ; use position restraints
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; do not save coordinates to .trr
nstvout                = 0         ; do not save velocities to .trr
nstfout                = 0         ; do not save forces to .trr
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 10000     ; update log file every 20 ps
nstenergy              = 10000     ; save energies every 20 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 398
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 398
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Berendsen
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 0.5                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = com

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1     ; start from state B
delta-lambda      = 0     ; stay in state B
" > $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB/r_npt.mdp


	$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB/r_npt.mdp \
		-c $WorkDir/MutationEquilibration/MD/StateB/confout.gro \
		-r $WorkDir/MutationEquilibration/MD/StateB/confout.gro \
		-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
		-o $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB/tpr.tpr \
		-maxwarn 2
	
done

# Running NVT simulations on parallel
cd $WorkDir/EquilibriumSimulation/Rep1/Equilibration

srun $GMX mdrun -s tpr.tpr -multidir $WorkDir/EquilibriumSimulation/Rep1/Equilibration/State*

# Short production simulation
# StateA (hybrid amino acid is set at wild-type state)

for i in 1
do
	cd $WorkDir/EquilibriumSimulation/Rep$i
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA
	cd $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA
	
	# Make index file for tc-grps
	$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateA/tpr.tpr -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF
	
	echo ";====================================================
; Equilibrium Simulations
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; save coordinates to .trr every 100 ps
nstvout                = 0         ; save velocities to .trr every 100 ps
nstfout                = 0         ; save forces to .trr every 100 ps
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 50000     ; update log file every 100 ps
nstenergy              = 50000     ; save energies every 100 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = yes        ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 398
gen-vel           = no           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 398
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 0     ; stay in state A
" > $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/f_equil.mdp


	$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/f_equil.mdp \
		-c $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA/confout.gro \
		-r $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateA/confout.gro \
		-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
		-o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/tpr.tpr \
		-maxwarn 2
	
done	


# StateB (hybrid amino acid is set at mutant state)

for i in 1
do
	cd $WorkDir/EquilibriumSimulation/Rep$i
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB
	cd $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB
	
	# Make index file for tc-grps
	$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateB/tpr.tpr -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF
	
	echo ";====================================================
; Equilibrium Simulations
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; save coordinates to .trr every 100 ps
nstvout                = 0         ; save velocities to .trr every 100 ps
nstfout                = 0         ; save forces to .trr every 100 ps
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 50000     ; update log file every 100 ps
nstenergy              = 50000     ; save energies every 100 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = yes        ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 398
gen-vel           = no           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 398
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1     ; start from state B
delta-lambda      = 0     ; stay in state B
" > $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/r_equil.mdp


	$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/r_equil.mdp \
		-c $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB/confout.gro \
		-r $WorkDir/EquilibriumSimulation/Rep$i/Equilibration/StateB/confout.gro \
		-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
		-o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/tpr.tpr \
		-maxwarn 2
		
done

# Running short production simulations on parallel
cd $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD

srun $GMX mdrun -s tpr.tpr -multidir $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/State*


# Fix the PBC
# State A (hybrid amino acid is set at wild-type state)
cd $WorkDir/EquilibriumSimulation

for i in 1
do
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC
	cd $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC


	echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/traj_comp.xtc \
									    -s $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/tpr.tpr \
									    -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC/md_center.xtc \
									    -center -pbc mol -ur compact \
									    -n $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/index.ndx
									
	echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC/md_center.xtc \
									    -s $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/tpr.tpr \
									    -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC/md_center_fit.xtc \
									    -fit rot+trans -n $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/index.ndx

	echo "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC/md_center_fit.xtc \
						    -s $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/tpr.tpr \
						    -dump 0 -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC/frame0.pdb \
						    -n $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/index.ndx
						
	rm $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/FixPBC/md_center.xtc

done

# State B (hybrid amino acid is set at mutant state)

for i in 1
do
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC
	cd $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC


	echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/traj_comp.xtc \
									    -s $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/tpr.tpr \
									    -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC/md_center.xtc \
									    -center -pbc mol -ur compact \
									    -n $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/index.ndx
									
	echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC/md_center.xtc \
									    -s $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/tpr.tpr \
									    -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC/md_center_fit.xtc \
									    -fit rot+trans -n $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/index.ndx

	echo "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC/md_center_fit.xtc \
						    -s $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/tpr.tpr \
						    -dump 0 -o $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC/frame0.pdb \
						    -n $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/index.ndx
						
	rm $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/FixPBC/md_center.xtc

done


# From the the complex simulation at high temperature
# 11 conformations were extracted equidistantly
# which subsequently would serve as the starting conformations
# for the multiple independent simulations

mkdir $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateA/ExtractedConformations
cd $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateA/ExtractedConformations

# State A (hybrid amino acid is set at wild-type state)
echo "System" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateA/traj_comp.xtc \
			-s $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateA/tpr.tpr \
			-o $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateA/ExtractedConformations/frame_.pdb \
			-sep -ur compact -pbc mol
			
mkdir $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateB/ExtractedConformations
cd $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateB/ExtractedConformations

# State A (hybrid amino acid is set at wild-type state)
echo "System" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateB/traj_comp.xtc \
			-s $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateB/tpr.tpr \
			-o $WorkDir/EquilibriumSimulation/Rep1/HighTemp_MD/StateB/ExtractedConformations/frame_.pdb \
			-sep -ur compact -pbc mol


			#######################################################################################################################################


# Sampling simulation at 300K
# NPT			
# StateA (hybrid amino acid is set at wild-type state)

for i in 1
do

	mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations
	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations
	
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA
	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA
	
	# Make index file for tc-grps
	$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateA/tpr.tpr -o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF

	echo ";====================================================
; Posres equilibration
;====================================================

; RUN CONTROL
;----------------------------------------------------
define       = -DPOSRES      ; use position restraints
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; do not save coordinates to .trr
nstvout                = 0         ; do not save velocities to .trr
nstfout                = 0         ; do not save forces to .trr
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 10000     ; update log file every 20 ps
nstenergy              = 10000     ; save energies every 20 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Berendsen
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 0.5                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = com

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 0     ; stay in state A
" > $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/f_npt.mdp

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/Equilibration
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/Equilibration
		
		$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/f_npt.mdp \
			-c $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/ExtractedConformations/frame_$j.pdb \
			-r $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateA/ExtractedConformations/frame_$j.pdb \
			-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
			-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/Equilibration/tpr.tpr \
			-maxwarn 2

	done
	
done


# StateB (hybrid amino acid is set at mutant state)
for i in 1
do

	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations
	
	mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB
	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB
	
	# Make index file for tc-grps
	$GMX make_ndx -f $WorkDir/MutationEquilibration/EM/StateB/tpr.tpr -o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/index.ndx <<EOF
"Protein" | "$LIG" | "$Ion"
"Water" | "NA" | "CL"
q
EOF

	echo ";====================================================
; Posres equilibration
;====================================================

; RUN CONTROL
;----------------------------------------------------
define       = -DPOSRES      ; use position restraints
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500,000 fs = 1000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; do not save coordinates to .trr
nstvout                = 0         ; do not save velocities to .trr
nstfout                = 0         ; do not save forces to .trr
nstxout-compressed     = 50000     ; xtc compressed trajectory output every 100 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 10000     ; update log file every 20 ps
nstenergy              = 10000     ; save energies every 20 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Berendsen
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 0.5                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = com

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1     ; start from state B
delta-lambda      = 0     ; stay in state B
" > $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/r_npt.mdp

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/Equilibration
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/Equilibration
		
		$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/r_npt.mdp \
			-c $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/ExtractedConformations/frame_$j.pdb \
			-r $WorkDir/EquilibriumSimulation/Rep$i/HighTemp_MD/StateB/ExtractedConformations/frame_$j.pdb \
			-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
			-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/Equilibration/tpr.tpr \
			-maxwarn 2

	done
	
done	

# Perform simulation

cd $WorkDir/EquilibriumSimulation/Rep1/MultiSimulations

srun $GMX mdrun -s tpr.tpr -multidir $WorkDir/EquilibriumSimulation/Rep1/MultiSimulations/State*/Rep*/Equilibration	

# MD			
# StateA (hybrid amino acid is set at wild-type state)

for i in 1
do

	echo ";====================================================
; Equilibrium Simulations
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 50000000      ; 2 * 50,000,000 fs = 100000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; save coordinates to .trr every 100 ps
nstvout                = 0         ; save velocities to .trr every 100 ps
nstfout                = 0         ; save forces to .trr every 100 ps
nstxout-compressed     = 5000      ; xtc compressed trajectory output every 10 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 50000     ; update log file every 100 ps
nstenergy              = 5000      ; save energies every 10 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = yes        ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = no           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 0     ; stay in state A
" > $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/f_equil.mdp

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do

		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD
		
		$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/f_equil.mdp \
			-c $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/Equilibration/confout.gro \
			-r $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/Equilibration/confout.gro \
			-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
			-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/tpr.tpr \
			-maxwarn 2

	done
	
done


# StateB (hybrid amino acid is set at mutant state)

for i in 1
do

	echo ";====================================================
; Equilibrium Simulations
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 50000000      ; 2 * 50,000,000 fs = 100000 ps
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 100           ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                = 0         ; save coordinates to .trr every 100 ps
nstvout                = 0         ; save velocities to .trr every 100 ps
nstfout                = 0         ; save forces to .trr every 100 ps
nstxout-compressed     = 5000      ; xtc compressed trajectory output every 10 ps
compressed-x-precision = 1000      ; precision with which to write to the compressed trajectory file
nstlog                 = 50000     ; update log file every 100 ps
nstenergy              = 5000      ; save energies every 10 ps
nstcalcenergy          = 100       ; calculate energies every 100 steps (default=100)

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = yes        ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = no           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-temp          = 300
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1     ; start from state B
delta-lambda      = 0     ; stay in state B
" > $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/r_equil.mdp

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do

		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD
		
		$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/r_equil.mdp \
			-c $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/Equilibration/confout.gro \
			-r $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/Equilibration/confout.gro \
			-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
			-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/tpr.tpr \
			-maxwarn 2

	done
	
done

# Perform simulation
cd $WorkDir/EquilibriumSimulation/Rep1/MultiSimulations
srun $GMX mdrun -s tpr.tpr -multidir $WorkDir/EquilibriumSimulation/Rep1/MultiSimulations/State*/Rep*/MD



# Fix PBC
# State A (hybrid amino acid is set at wild-type state)
for i in 1
do

	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA 

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC
		
		echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/traj_comp.xtc \
										-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/tpr.tpr \
										-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC/md_center.xtc \
										-center -pbc mol -ur compact \
										-n $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/index.ndx
	
		echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC/md_center.xtc \
									-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/tpr.tpr \
									-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC/md_center_fit.xtc \
									-fit rot+trans -n $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/index.ndx
									
		echo "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC/md_center_fit.xtc \
							-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/tpr.tpr \
							-dump 0 -o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC/frame0.pdb \
							-n $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/index.ndx
						
		rm $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FixPBC/md_center.xtc		
	
	done
done

	
# State B (hybrid amino acid is set at mutant state)
for i in 1
do

	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC
		
		echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/traj_comp.xtc \
										-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/tpr.tpr \
										-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC/md_center.xtc \
										-center -pbc mol -ur compact \
										-n $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/index.ndx
	
		echo "Protein_${LIG}_${Ion}" "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC/md_center.xtc \
									-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/tpr.tpr \
									-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC/md_center_fit.xtc \
									-fit rot+trans -n $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/index.ndx
									
		echo "Protein_${LIG}_${Ion}" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC/md_center_fit.xtc \
							-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/tpr.tpr \
							-dump 0 -o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC/frame0.pdb \
							-n $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/index.ndx
						
		rm $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FixPBC/md_center.xtc		
	
	done
done
	

				###################################################################################################################


# Non-Equilibrium transition simulation
# Extracting frames equidistantly along the equilibrium simulation trajectory 
# State A (hybrid amino acid is set at wild-type state)

for i in 1
do
	
	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FrameExtraction
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FrameExtraction
	
		echo "System" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/traj_comp.xtc \
					-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/tpr.tpr \
					-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FrameExtraction/frame_.pdb \
					-ur compact -pbc mol -skip 1200 -sep

	done
	
done


# State B (hybrid amino acid is set at mutant state)

for i in 1
do
	
	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FrameExtraction
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FrameExtraction
	
		echo "System" | $GMX trjconv -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/traj_comp.xtc \
					-s $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/tpr.tpr \
					-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FrameExtraction/frame_.pdb \
					-ur compact -pbc mol -skip 1200 -sep

	done
	
done


				###################################################################################################################


# Prepare tpr files for the non-equilibrium transition btw WT->MT and MT->WT		
# State A (hybrid amino acid is set at wild-type state)
for i in 1
do
	
	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA
	
	echo ";====================================================
; Non-equilibrium transition
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500000 fs = 1 ns
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 1             ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                 = 0         ; save coordinates to .trr every 20 ps
nstvout                 = 0         ; save velocities to .trr every 20 ps
nstfout                 = 0         ; save forces to .trr every 20 ps
nstxout-compressed      = 10000     ; xtc compressed trajectory output every 20 ps
compressed-x-precision  = 1000      ; precision with which to write to the compressed trajectory file
nstlog                  = 5000      ; update log file every 10 ps
nstenergy               = 1000      ; save energies every 2 ps
nstcalcenergy           = 1         ; calculate energies at every step

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 0     ; start from state A
delta-lambda      = 2e-06 ; complete transition in this number of steps
sc-coul           = yes   ; use soft-core also for coulombic interactions
sc-alpha          = 0.3   ; soft-core
sc-sigma          = 0.25  ;
sc-power          = 1     ;
nstdhdl           = 1     ; write to dhdl at each step
" > $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/f_nonequil.mdp

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/NonEquilibriumTransition
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/NonEquilibriumTransition
		
		for ((k=0;k<9;k++))
		do
		
			mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/NonEquilibriumTransition/Frame$k
			cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/NonEquilibriumTransition/Frame$k
		
			$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/f_nonequil.mdp \
				-c $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FrameExtraction/frame_$k.pdb \
				-r $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/MD/FrameExtraction/frame_$k.pdb \
				-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
				-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateA/Rep$j/NonEquilibriumTransition/Frame$k/tpr.tpr \
				-maxwarn 3
	
		done
	done
	
done			
			
			
# State B (hybrid amino acid is set at mutant state)			
for i in 1
do
	
	cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB
	
	echo ";====================================================
; Non-equilibrium transition
;====================================================

; RUN CONTROL
;----------------------------------------------------
integrator   = sd            ; stochastic leap-frog integrator
nsteps       = 500000        ; 2 * 500000 fs = 1 ns
dt           = 0.002         ; 2 fs
comm-mode    = Linear        ; remove center of mass translation
nstcomm      = 1             ; frequency for center of mass motion removal

; OUTPUT CONTROL
;----------------------------------------------------
nstxout                 = 0         ; save coordinates to .trr every 20 ps
nstvout                 = 0         ; save velocities to .trr every 20 ps
nstfout                 = 0         ; save forces to .trr every 20 ps
nstxout-compressed      = 10000     ; xtc compressed trajectory output every 20 ps
compressed-x-precision  = 1000      ; precision with which to write to the compressed trajectory file
nstlog                  = 5000      ; update log file every 10 ps
nstenergy               = 1000      ; save energies every 2 ps
nstcalcenergy           = 1         ; calculate energies at every step

; BONDS
;----------------------------------------------------
constraint_algorithm   = lincs      ; holonomic constraints
constraints            = h-bonds    ; constrain H-bonds
lincs-iter             = 2          ; accuracy of LINCS (1 is default)
lincs-order            = 6          ; also related to accuracy (4 is default)
lincs-warnangle        = 30         ; maximum angle that a bond can rotate before LINCS will complain (30 is default)
continuation           = no         ; formerly known as 'unconstrained-start' - useful for exact continuations and reruns

; NEIGHBOR SEARCHING
;----------------------------------------------------
cutoff-scheme         = Verlet ; group or Verlet
ns-type               = grid   ; search neighboring grid cells
nstlist               = 10     ; 20 fs (default is 10)
rlist                 = 1.0    ; short-range neighborlist cutoff (in nm)
pbc                   = xyz    ; 3D PBC

; ELECTROSTATICS & EWALD
;----------------------------------------------------
coulombtype      = PME                       ; Particle Mesh Ewald for long-range electrostatics
coulomb-modifier = Potential-shift-Verlet
rcoulomb         = 1.0                       ; short-range electrostatic cutoff (in nm)
ewald-geometry   = 3d                        ; Ewald sum is performed in all three dimensions
pme-order        = 4                         ; interpolation order for PME (default is 4)
fourierspacing   = 0.12                      ; grid spacing for FFT
ewald-rtol       = 1e-5                      ; relative strength of the Ewald-shifted direct potential at rcoulomb

; VAN DER WAALS
;----------------------------------------------------
vdw-type          = Cut-off      ; potential switched off at rvdw-switch to reach zero at rvdw
vdw-modifier      = Potential-shift-Verlet
rvdw              = 1.0          ; van der Waals cutoff (in nm)
DispCorr          = EnerPres     ; apply analytical long range dispersion corrections for Energy and Pressure

; TEMPERATURE COUPLING (Langevin)
;----------------------------------------------------
tc-grps           = System
tau-t             = 1.0
ref-t             = 300
gen-vel           = yes           ; Velocity generation (if gen-vel is 'yes', continuation should be 'no')
gen-seed          = -1

; PRESSURE COUPLING
;----------------------------------------------------
pcoupl           = Parrinello-Rahman
pcoupltype       = isotropic            ; uniform scaling of box vectors
tau_p            = 2.0                  ; time constant (ps)
ref_p            = 1.0                  ; reference pressure (bar)
compressibility  = 4.5e-05              ; isothermal compressibility of water (bar^-1)
refcoord-scaling = no

; FREE ENERGY
;----------------------------------------------------
free-energy       = yes
init-lambda       = 1         ; start from state B
delta-lambda      = -2e-06  ; complete transition in this number of steps
sc-coul           = yes   ; use soft-core also for coulombic interactions
sc-alpha          = 0.3   ; soft-core
sc-sigma          = 0.25  ;
sc-power          = 1     ;
nstdhdl           = 1     ; write to dhdl at each step
" > $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/r_nonequil.mdp

	for j in 0 1 2 3 4 5 6 7 8 9 10
	do
		mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/NonEquilibriumTransition
		cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/NonEquilibriumTransition
		
		for ((k=0;k<9;k++))
		do
		
			mkdir $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/NonEquilibriumTransition/Frame$k
			cd $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/NonEquilibriumTransition/Frame$k
		
			$GMX grompp -f $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/r_nonequil.mdp \
				-c $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FrameExtraction/frame_$k.pdb \
				-r $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/MD/FrameExtraction/frame_$k.pdb \
				-p $WorkDir/Mut_coordinate_topology/Mut_hybrid_topol/system.top \
				-o $WorkDir/EquilibriumSimulation/Rep$i/MultiSimulations/StateB/Rep$j/NonEquilibriumTransition/Frame$k/tpr.tpr \
				-maxwarn 3
	
		done
	done
	
done	

# Perform simulation
cd $WorkDir

srun $GMX mdrun -s tpr.tpr -x traj_comp.xtc -c confout.gro \
		-e ener.edr -g md.log -cpi state.cpt -dhdl dhdl.xvg \
		-multidir $WorkDir/EquilibriumSimulation/Rep1/MultiSimulations/StateA/Rep*/NonEquilibriumTransition/Frame*

srun $GMX mdrun -s tpr.tpr -x traj_comp.xtc -c confout.gro \
		-e ener.edr -g md.log -cpi state.cpt -dhdl dhdl.xvg \
		-multidir $WorkDir/EquilibriumSimulation/Rep1/MultiSimulations/StateB/Rep*/NonEquilibriumTransition/Frame*
