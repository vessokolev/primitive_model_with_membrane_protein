#!/usr/bin/env python3

inp_pdb_file = 'example_input.pdb' # the PDB file containing the protein, ions, membrane
                                      # and sizes of the simulation box (as CRYST1 record)

lj_param_file = 'lj.txt'              # 12-6 Lennard-Jones pair potentil parameters file

charge_file = 'charges.txt'           # the file containing the atomic charges of the protein
                                      # atoms

num_steps = 50000000                  # number of MC steps to perform (that includes all steps,
                                      # it is not limited only to the successful ones)

charge_on_el = [-1.2, 1.2]            # number of electrons on each electrod multiplied by the
                                      # sign of the electrode charge

z_limits = [4.25/2, 5.0, 5.0, 4.25/2] # min dist b/w ions and electrodes or ions and membrane
                                      # in Angstroms!

stage_id  = 0                         # stage_id  = 1 - open membrane
                                      # stage_id != 1 - closed membrane
                                      #
                                      # IMPORTANT! When change from open to close, correct the
                                      #            ion charges bellow (see 'na_ion_crg' and
                                      #            'cl_ion_crg').

num_bins = 500                        # Number of bins that need to be created for the histogram.

freq = 10000                          # How often to write a frame to XTC trajectory (in number
                                      # of successful steps).

displacement = 1.0                    # number in (0,1] - scaling the displement with respect
                                      # to the shortest size of the simulation box. Setting 1
                                      # is optimal for most of the cases.

d_pair_crit = 0.02                    # the minimum allowable distance between two atoms, in nm,
                                      # 0.0 for auto

lj_cutoff = 0.0                       # the cutoff distance for computing 12-6 LJ potential, in
                                      # nm, 0.0 for auto

na_ion_crg = 1.2307                   # the charge of the positive (sodium) ions in number of
                                      # elementary charges (positive number)

cl_ion_crg = - na_ion_crg             # the charge of the negative (chlorine) ions in number of
                                      # elementary charges (negative number)

f = 138935.45838031892                # multiplyer to q_i * q_j in the Coulomb pair potential
                                      # formula, in J.nm/mol

T = 298.15                            # the temperature of the system, in K

R = 8.3144598                         # the universal gas constant, in J/mol/K

eps = 78.6                            # relative dielectic permittivity of the solvent

eps0 = 60.0                           # the relative dielectic permittivity of the solvent
                                      # implemented by the formula for obtaining the distance
                                      # dependable relative dielectic permittivity

mu = 1.0                              # the decay used in the formula for obtaining the distance
                                      # dependable relative dielectic permittivity,
                                      # in 1/nm (NOT IN ANGSTROMS!!!)

membrane_resname = 'MEB'              # the resudule name of the membrane atoms (in PDB file)

ion_resname = ['NA', 'CL']            # the atom and residue names of the ions (in PDB file)


###############################################################################
#                  DO NOT MODIFY THE CODE BELLOW THIS LINE                    #
###############################################################################

def read_pdb(inp_pdb_file):

    # We presume here that ONLY ONE PROTEIN molecule is accommodated
    # in the simulation box.

    aname = []

    resname = []

    coord = []

    coord_pos  = [[30,38],[39,46],[47,54]]

    with open(inp_pdb_file) as f_obj:

       for line in f_obj:

          if line[0:6] == 'ATOM  ' or line[0:6] == 'HETATM':

             tmp = line.rstrip()

             aname += [tmp[12:16].split()[0].upper()]

             resname += [tmp[17:20].split()[0].upper()]

             coord_ = [0.0, 0.0, 0.0]

             for i in range(3):

                coord_[i] = float(tmp[coord_pos[i][0]:coord_pos[i][1]])/10.0

             coord += [coord_]

          elif line[0:6] == 'CRYST1':

             tmp = line.rstrip()

             box = [float(line[6:15]), float(line[15:24]), float(line[24:33])]


    return aname, resname, coord, box


def read_lj_params(lj_param_file):

    aname = []

    lj_s = []

    lj_e = []

    with open(lj_param_file) as f_obj:

       for line in f_obj:

           tmp = line.rstrip().split()

           if len(tmp) >= 3:

               aname += [tmp[0].upper()]

               lj_s += [float(tmp[1])]

               lj_e += [float(tmp[2])]

    return aname, lj_s, lj_e


def assign_lj_params(aname, resname, lj_aname, membrane_resname):

    lj_assigned = [-1 for i in aname]

    for i in range(len(aname)):

        if aname[i] != membrane_resname:

            if not aname[i] in lj_aname:

                print('ERROR: The atom '+aname[i]+' does not have any 12-6 LJ potential parameters described!')

                import sys

                sys.exit(1)

            else:

                if resname[i] != membrane_resname:

                    indx = lj_aname.index(aname[i])

                    lj_assigned[i] = indx

    return lj_assigned


def assign_charge(charge_file):

    protein_charge = []

    with open(charge_file, 'r') as f_obj:

        for line in f_obj:

            tmp = line.rstrip().split()

            if len(tmp) >= 2:

                protein_charge += [float(tmp[1])]

    return protein_charge


def complete_charge_assignment(aname, protein_charge, resname):

    def updater(charge, unique_charge):

        if not charge in unique_charge:

            unique_charge += [charge]

            return len(unique_charge) - 1
        else:
            return unique_charge.index(charge)


    unique_charge = []

    charge = [updater(i, unique_charge) for i in protein_charge]

    counter = 0

    for i,j in zip(aname[len(protein_charge):], resname[len(protein_charge):]):

        if i.split()[0] == 'NA' and j.split()[0] == 'NA':

            charge += [updater(na_ion_crg, unique_charge)]

        elif i.split()[0] == 'CL' and j.split()[0] == 'CL':

            charge += [updater(cl_ion_crg, unique_charge)]

        else:

            charge += [updater(0.0, unique_charge)]

    return charge, unique_charge


def get_atom_position(coord, resname,  membrane_resname):

    pos = []

    min_mem_z = 0.0

    max_mem_z = 0.0

    flag = True

    for i in range(1,len(coord[1:])):

        if resname[i] == membrane_resname:

            if flag:

                min_mem_z = coord[i][2]
                max_mem_z = coord[i][2]

                flag = False

            else:

                if coord[i][2] < min_mem_z:

                    min_mem_z = coord[i][2]

                if coord[i][2] > max_mem_z:

                    max_mem_z = coord[i][2]

    for i in range(len(resname)):

       if resname[i] == membrane_resname:

           pos += [1]

       else:

           if coord[i][2] > min_mem_z and coord[i][2] < max_mem_z:

               pos += [1]

           elif coord[i][2] >= min_mem_z:

               pos += [2]

           else:

               pos += [0]

    return pos, min_mem_z, max_mem_z


def get_component_id(aname, resname, membrane_resname, ion_resname):

    component_id = []

    for j in resname:

        if j == membrane_resname:

            component_id += [0]

        elif j in ion_resname:

            component_id += [2]

        else:

            component_id += [1]


    return component_id


def get_ion_serials(aname, resname, ion_resname):

    ion_serial =[]

    counter = 1

    for i, j in zip(aname, resname):

        if i == j and i in ion_resname:

            ion_serial += [counter]

        counter += 1

    return ion_serial


def get_pro_serials(aname, resname, ion_resname, membrane_resname):

    pro_serial =[]

    counter = 1

    for i, j in zip(aname, resname):

        if i != j and not i in ion_resname and j !=membrane_resname:

            pro_serial += [counter]

        counter += 1

    return pro_serial


######### END OF THE FUNCTION DECLARATIONS #########

aname, resname, coord ,box = read_pdb(inp_pdb_file)

lj_aname, lj_s, lj_e = read_lj_params(lj_param_file)

lj_assigned = assign_lj_params(aname, resname, lj_aname, membrane_resname)

protein_charge = assign_charge(charge_file)

charge, unique_charge = complete_charge_assignment(aname, protein_charge, resname)

pos, min_mem_z, max_mem_z = get_atom_position(coord, resname, membrane_resname)

component_id = get_component_id(aname, resname, membrane_resname, ion_resname)

ion_serial = get_ion_serials(aname, resname, ion_resname)

pro_serial = get_pro_serials(aname, resname, ion_resname, membrane_resname)

import numpy

charge = numpy.array(charge, dtype = int) + 1

charge_pos = []

charge_neg = []

num_pos = 0

num_neg = 0

for i in ion_serial:

   j = charge[i - 1]

   if unique_charge[j - 1] < 0.0:

       charge_neg += [unique_charge[j - 1]]

       num_neg += 1

   elif unique_charge[j - 1] > 0.0:

       charge_pos += [unique_charge[j - 1]]

       num_pos += 1

total_crg = numpy.array([-num_neg, num_pos], dtype = numpy.float64)

unique_charge = numpy.array(unique_charge, dtype = numpy.float64) * numpy.sqrt(f / R / T / eps)

lj_e = numpy.array(lj_e, dtype = numpy.float64) * 4 / R / T

lj_e = numpy.sqrt(lj_e)

lj_s = numpy.array(lj_s, dtype = numpy.float64) / 2

lj_assigned = numpy.array(lj_assigned, dtype = int) + 1

coord = numpy.array(coord, dtype = numpy.float64)

box = numpy.array(box, dtype = numpy.float64) / 10

component_id = numpy.array(component_id, dtype = int)

ion_serial = numpy.array(ion_serial, dtype = int)

pro_serial = numpy.array(pro_serial, dtype = int)

params_int = numpy.array([num_steps, stage_id, freq, num_bins], dtype = int)

params_float = numpy.array([displacement, d_pair_crit, lj_cutoff], dtype = numpy.float64)

charge_on_el = numpy.array(charge_on_el, dtype = numpy.float64) * numpy.sqrt(f / R / T / eps)

z_limits = numpy.array(z_limits, dtype = numpy.float64) / 10

eps = numpy.array([eps, eps0, mu], dtype = numpy.float64)

fRT = numpy.array([f, R, T], dtype = numpy.float64)

z_limits[1] -= min_mem_z
z_limits[1] = -z_limits[1]
z_limits[2] += max_mem_z
z_limits[3] = box[2] - z_limits[3]

import h5py

hd5_obj = h5py.File('topo_in.hdf5', 'w')

hd5_obj['coord'] = coord

hd5_obj['pos'] = pos

hd5_obj['lj_e'] = lj_e

hd5_obj['lj_s'] = lj_s

hd5_obj['lj_assigned'] = lj_assigned

hd5_obj['component_id'] = component_id

hd5_obj['charge'] = charge

hd5_obj['unique_charge'] = unique_charge

hd5_obj['box'] = box

hd5_obj['ion_serial'] = ion_serial

hd5_obj['pro_serial'] = pro_serial

hd5_obj['params_int'] = params_int

hd5_obj['params_float'] = params_float

hd5_obj['charge_on_el'] = charge_on_el

hd5_obj['z_limits'] = z_limits

hd5_obj['eps'] = eps

hd5_obj['fRT'] = fRT

hd5_obj['total_crg'] = total_crg

hd5_obj.close()

