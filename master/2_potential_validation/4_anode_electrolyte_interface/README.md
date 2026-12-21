# Anode-Electrolyte Interface Validation

The interfacial properties predicted by the developed HDNNP were evaluated against AIMD reference simulations.

## Density Profile

Atomic configurations obtained from HDNNP-MD simulations were converted from LAMMPS data files to VASP POSCAR files using OVITO.

These configurations were used as initial structures for AIMD simulations. Shell scripts were used to automate the preparation of simulation directories and HPC job submission.

## RDF and Coordination Number

During structural data conversion, atom types were manually assigned to distinguish atoms of the same element in different chemical environments:

- Metallic Zn and Zn ions
- Oxygen atoms in sulfate ions and water molecules

These atom-type assignments enabled species-specific RDF and coordination number analysis.