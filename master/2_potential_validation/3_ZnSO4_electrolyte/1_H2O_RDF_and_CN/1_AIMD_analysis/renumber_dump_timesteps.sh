#!/bin/bash
	
# Renumbers timestep indices in a LAMMPS dump file
# to produce sequential indices for rerun-based RDF and CN analysis.
# Atomic coordinates are preserved.
	
	    awk '
    BEGIN { step=0 }
    /ITEM: TIMESTEP/ { print; getline; print step; step++; next }
    { print } 
    ' "dump" > temp && mv temp "dump_new"

