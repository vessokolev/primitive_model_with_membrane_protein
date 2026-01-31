#!/usr/bin/env python3


if __name__ == '__main__':

    import gridmanager # Be sure you have this module in your Python paths!
    import numpy       # You can install this from your distribution repos.
    import sys         # Standard part of Python.

    from config import * # Importing the parameters for generating the grid
                         # lattice and insert the ions.

    pdb_in, box, shift_z, grid_lattice, num_ions, pdb_out = \
        gridmanager.read_input(sys, numpy)


    #################################################################
    ####    DO NOT EDIT THE CODE BELLOW UNLESS YOU KNOWN WHAT    ####
    ####           DO YOU WANT TO ACHIEVE BY DOING THAT          ####
    #################################################################

    #
    # Be sure the ion residue names match the format:
    #
    ion_resname = ['{:<3}'.format(i.split()[0]) for i in ion_resname]

    #
    # Assign the ion atoms names based on the residue names:
    #
    ion_aname = ['{:<4}'.format(i.split()[0]) for i in ion_resname]

    # If the supplied input lattice parameter is less than 'd_ion_ion',
    # do the assignment bellow:

    if grid_lattice < d_ion_ion:

        print('\nWARNING: The grid lattice parameter is set too low! ' +\
              'Automatically re-setting its value to ' + str(d_ion_ion) + \
               ' Angstroms.')

        grid_lattice = d_ion_ion

    anum, aname, resname, resnum, coord = gridmanager.pdb_reader(pdb_in)

    coord = numpy.array(coord, dtype = numpy.float64)

    box_l = max(coord[:, 2]) - min(coord[:, 2])

    if box_l >= box[2]:
        print('\nFATAL ERROR: The requested size of the sumation box ' + \
              'in z direction')
        print('(' + sys.argv[2] + ' Angstroms) cannot accommodate all ' + \
              'atoms of the')
        print('protein and membrane! The actual length of the atomis ' + \
              'structure listed')
        print('inside the input PDB file is ' + str(box_l) + 'Angstroms!\n')

        sys.exit(1)


    box, coord, grid_nodes_cont_id, grid_nodes_coord = \
        gridmanager.get_grid_and_insert_ions(sys, numpy, coord, box, d_ion_mem, \
                                             shift_z, grid_lattice, ion_resname, \
                                             resname, mem_resname)

    indx_pos = gridmanager.get_index_pos(sys, numpy, grid_nodes_cont_id, \
                                         num_ions)

    gridmanager.write_pdb(pdb_out, ion_aname, ion_resname, box, aname, \
                          resname, resnum, coord, grid_nodes_coord, num_ions, \
                          indx_pos)

    sys.exit(0)

