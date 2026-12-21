# HDNNP Training

A high-dimensional neural network potential (HDNNP) was trained using SIMPLE-NN based on DFT reference data generated with VASP.

The symmetry function parameters were adapted from the SIMPLE-NN reference configuration to accommodate a six-element system (Sr, Ti, O, H, S, and Zn).

## Workflow

1. Collection and organization of VASP OUTCAR files.
2. Selection and sampling of atomic configurations.
3. Preparation of structure lists and symmetry function parameters.
4. Symmetry function generation and data preprocessing using SIMPLE-NN.
5. Neural network training using the preprocessed data.

## Included Files

- `input.yaml`: Preprocessing and training configurations.
- `params_six`: Symmetry function parameters adapted for six elements.
- `run.py`: SIMPLE-NN execution script.
- `structure_list.example`: Example format for organizing reference structures.

The complete training dataset, original structure list, detailed sampling conditions, and trained potential are not included.