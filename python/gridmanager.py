##########################################################################
# Helper module supporting the insertion of ions inside a simulation box #
# that already contains protein and membrane.                            #
##########################################################################
#
# Author : Veselin Kolev <vesso.kolev@gmail.com>
# Version: 2018083000
# License: GPLv2
#

def read_input(sys, numpy):

    # This function reads the input taken from the command line execution and assigns
    # it to the ouput parameters. See bellow the description of the parameters.

    if len(sys.argv) != 10:

        print('\nUnsufficient number of parameters!\n')

        print('Invoke the program as:\n')

        print(sys.argv[0] + ' pdb_in box_z grid_lattice np_l nn_l np_r nn_r pdb_out\n')

        print('where:\n')

        print('   pdb_in - the input PDB file containing ONLY the protein and membrane atoms\n')

        print('   box_z - the z-size of the simulation box (in Angstroms)\n')

        print('   shift_z - the shift of the atom coordinates in z-direction in Angstroms,')
        print('             taken with respect to the center of the box in z (use 0.0 if')
        print('             not shift is required, that is the default).\n')

        print('   grid_lattice - the grid lattice of the grid employed for searching for the')
        print('                  initial positions of the ions (in Angstroms)\n')

        print('   np_l - the number of Na ions in the left sub-volume of the simulation box\n')

        print('   nn_l - the number of Cl ions in the left sub-volume of the simulation box\n')

        print('   np_r - the number of Na ions in the right sub-volume of the simulation box\n')

        print('   nn_r - the number of Cl ions in the right sub-volume of the simulation box\n')

        print('   pdb_out - the out PDB file containing the protein, membrane atomsm, and ions\n')

        sys.exit(1)

    pdb_in = sys.argv[1]

    box = numpy.array([0.0, 0.0, float(sys.argv[2])], dtype = float)

    shift_z = float(sys.argv[3])

    grid_lattice = float(sys.argv[4])

    num_ions = [0, 0, 0, 0]

    num_ions[0] = int(sys.argv[5])

    num_ions[1] = int(sys.argv[6])

    num_ions[2] = int(sys.argv[7])

    num_ions[3] = int(sys.argv[8])

    pdb_out = sys.argv[9]

    return pdb_in, box, shift_z, grid_lattice, num_ions, pdb_out


def check_if_membrane_fits_protein(sys, coord, pro_indx, mem_indx):

    # Obtain the minimum and maximum position of the membrane atoms:

    min_mem = coord[mem_indx[0], :].copy()

    max_mem = coord[mem_indx[0], :].copy()


    for i in mem_indx[1:]:

        for j in range(3):

            if coord[i, j] < min_mem[j]:

                min_mem[j] = coord[i, j]

            if coord[i, j] > max_mem[j]:

                max_mem[j] = coord[i, j]


    # Obtain the minimum and maximum position of the protein atoms:

    min_pro = coord[pro_indx[0], :].copy()

    max_pro = coord[pro_indx[0], :].copy()


    for i in pro_indx[1:]:

        for j in range(3):

            if coord[i, j] < min_pro[j]:

                min_pro[j] = coord[i, j]

            if coord[i, j] > max_pro[j]:

                max_pro[j] = coord[i, j]


    # If the membrane fits the protein that means the minimum and maximum
    # coordinates of the membrane in x and y directions are bigger than
    # those of the protein.

    direction = ['x', 'y']

    for i in range(2):

        if min_mem[i] > min_pro[i]:

            print('\nFATAL ERROR: The membrane does not fit the protein in '+direction[i]+'!')
            print('             The minimum position of the membrane atoms in '+direction[i])
            print('             is bigger than the minimum position of the protein atoms!\n')

            sys.exit(1)

        if max_mem[i] < max_pro[i]:

            print('\nFATAL ERROR: The membrane does not fit the protein in '+direction[i]+'!')
            print('             The minimum position of the membrane atoms in '+direction[i])
            print('             is lower than the minimum position of the protein atoms!\n')

            sys.exti(1)


    # Return the center of the membrane:

    return min_mem, max_mem, min_mem + (max_mem - min_mem) / 2


def check_the_lattice_correctness(numpy, coord, mem_indx):

    mem_coord = numpy.zeros(shape = (len(mem_indx), 3))

    for i in range(len(mem_indx)):

        mem_coord[i, :] = coord[mem_indx[i], :]

    lattice = numpy.array([0.0, 0.0, 0.0])

    for dimen in range(3):

        sorted_ = numpy.array([j for j in numpy.unique([i for i in numpy.sort(mem_coord[:, dimen])])])

        diff = [sorted_[i + 1] - sorted_[i] for i in range(len(sorted_) - 1)]

        lattice[dimen] = sum(diff) / len(diff)


    if numpy.sqrt(lattice[0] * lattice[1]) - (lattice[0] + lattice[1]) / 2 > 0.01:

        print('FATAL ERROR: It seems that the lattice parameters in x and y directions')
        print('are not the same. This script operates on a membrane which lattice parameters')
        print('in x and y directions are statistically the same (within some error). For the')
        print('investigated membrane:\n')
        print('l[x] =',lattice[0], ' l[y] =', lattice[1],'(both in Angstroms)\n')

        sys.exit(1)

    if numpy.sqrt(lattice[1] * lattice[2]) - (lattice[1] + lattice[2]) / 2 > 0.01:

        print('FATAL ERROR: It seems that the lattice parameters in y and z directions')
        print('are not the same. This script operates on a membrane which lattice parameters')
        print('in y and z directions are statistically the same (within some error). For the')
        print('investigated membrane:\n')
        print('l[y] =',lattice[0], ' l[z] =', lattice[1],'(both in Angstroms)\n')

        sys.exit(1)

    min_mem = numpy.array([min(mem_coord[:, 0]), min(mem_coord[:, 1]), min(mem_coord[:, 2])])

    max_mem = numpy.array([max(mem_coord[:, 0]), max(mem_coord[:, 1]), max(mem_coord[:, 2])])

    return lattice, min_mem, max_mem


def generate_sub_volume_PDB_records(f_obj, ion_aname, ion_resname, counter, resnum, indx_pos, \
                                    num_ions, grid_nodes_coord):

    # This subroutine generates and writes down the ATOM and HETATM record lines
    # containing information related to the newly inserted ions (atom serial number,
    # atom name, residue name, residue number, coordinates).

    aname = []

    resname = []

    for i in range(2):

        aname += [ion_aname[i] for j in range(num_ions[i])]

        resname += [ion_resname[i] for j in range(num_ions[i])]

    k = 0

    for i in indx_pos:

        # The PDB format specifies the atom serial numbers as
        # integers between 1 and 99999. If there are more
        # than 99999 atoms the sequence of the atom serial
        # numbers used in ATOM and HETATM records needs to be
        # restarted.

        if counter == 99999:

            counter = 0

        counter += 1

        # The PDB format specifies the residue numbers as
        # integers between 1 and 9999. If there are more than
        # 9999 residues in the PDB file, described as a set of
        # ATOM and HETATM records, and the residue number becomes
        # bigger than 9999, the sequence counting the residue
        # number need to be restarted (starting from 1):

        if resnum == 9999:

            resnum = 0

        resnum += 1

        # Complete the PDB line entry by expanding the string
        # 'str_':

        str_ = 'ATOM  '
        str_ += '{:5d}'.format(counter) + ' '
        str_ += '{:<4}'.format(aname[k]) + ' '
        str_ += '{:<3}'.format(resname[k]) + '  '
        str_ += '{:4d}'.format(resnum) + '    '
        str_ += '{:8.3f}'.format(grid_nodes_coord[0][i[0]])
        str_ += '{:8.3f}'.format(grid_nodes_coord[1][i[1]])
        str_ += '{:8.3f}'.format(grid_nodes_coord[2][i[2]])

        k += 1

        f_obj.write(str_ + '\n')

    return counter, resnum


def write_pdb(pdb_file, ion_aname, ion_resname, box, aname, resname, resnum, \
              coord, grid_nodes_coord, num_ions, indx_pos):

    str_to_add = '  90.00  90.00  90.00 P 21 21 21   1'

    # Write out the PDB output:
    f_obj = open(pdb_file, 'w')

    cryst_1_rec = 'CRYST1' + \
                  '{:9.3f}'.format(box[0]) + \
                  '{:9.3f}'.format(box[1]) + \
                  '{:9.3f}'.format(box[2]) + \
                  str_to_add

    f_obj.write(cryst_1_rec+'\n')

    counter = 0

    for i, j, k, l in zip(aname, resname, resnum, coord):

        if counter == 99999:

            counter = 0

        counter += 1

        str_ = 'ATOM  '
        str_ += '{:5d}'.format(counter) + ' '
        str_ += '{:<4}'.format(i) + ' '
        str_ += '{:<3}'.format(j) + '  '
        str_ += '{:4d}'.format(k) + '    '
        str_ += '{:8.3f}'.format(l[0])
        str_ += '{:8.3f}'.format(l[1])
        str_ += '{:8.3f}'.format(l[2])

        f_obj.write(str_ + '\n')

    counter, resnum = generate_sub_volume_PDB_records(f_obj, ion_aname, ion_resname, counter, max(resnum), \
                                                      indx_pos[0], num_ions[0:2], grid_nodes_coord)

    counter, resnum = generate_sub_volume_PDB_records(f_obj, ion_aname, ion_resname, counter, resnum, \
                                                      indx_pos[1], num_ions[2:], grid_nodes_coord)

    f_obj.close()

    return None


def pdb_reader(pdb_file):

    # Bonzai code that reads ATOM and HETATM records from PDB files.

    storage = []

    patterns_len = [[6, 11], \
                    [12, 15], \
                    [17, 20], \
                    [22, 26], \
                    [30, 38], \
                    [38, 46], \
                    [46, 54]]

    patterns_type = [int, \
                     lambda x: '{:<4}'.format(x.split()[0]), \
                     lambda x: '{:<3}'.format(x.split()[0]), \
                     int, \
                     float, \
                     float, \
                     float]

    with open(pdb_file, 'r') as f_obj:

        for line in f_obj:

            if line[0:6] == 'ATOM  ' or line[0:6] == 'HETATM':

                storage += [[j(line[i[0]:i[1]]) for i, j in zip(patterns_len, patterns_type)]]

    tmp = [[], [], [], [], []]

    sep = [[0, 1], \
           [1, 2], \
           [2, 3], \
           [3, 4], \
           [4, 7]]

    for i in storage:

        for j in range(4):

            tmp[j] += i[sep[j][0]:sep[j][1]]

        tmp[4] += [i[sep[4][0]:sep[4][1]]]

    # NOTE: anum, aname, resname, resnum, coord = tmp

    return tmp


def get_index_pos(sys, numpy, grid_nodes_cont_id, num_ions):

    indx_pos = []

    volume_str = ['left', 'right']

    t = [[0, 1], [2, 3]]

    for i in range(2):

        selection = numpy.where(grid_nodes_cont_id == 5 + i)

        indx = []

        for p, q, r in zip(selection[0], selection[1], selection[2]):

            indx += [[p, q, r]]

        if num_ions[t[i][0]] + num_ions[t[i][1]] > len(indx):

            print('\nFATAL ERROR: It is not possible to accommodate ' + str(num_ions[t[i][0]]) + \
                  ' Na and ' + str(num_ions[t[i][1]]) + ' Cl ions inside the ' +volume_str[i]+ \
                  ' right-volume of the simulation box (no enough free nodes on he grid there)!\n')

            sys.exit(1)

        # Generate a sample (this is the way to select 'num_ions[2]' Na and 'num_ions[3]'
        # Cl ions from the grid:
        sample = numpy.arange(len(indx))

        # Randomly pickup the first 'num_ions[i] + num_ions[i+1]' nodes:
        numpy.random.shuffle(sample)

        indx_pos += [[indx[i] for i in sample[0:num_ions[t[i][0]] + num_ions[t[i][1]]]]]

    return indx_pos


def get_grid_and_insert_ions(sys, numpy, coord, box, d_ion_mem, shift_z, grid_lattice, \
                             ion_resname, resname, mem_resname):

    # Collect the indexes of the membrane atoms. Check if the atom residue name
    # is equal to the one assigned to 'mem_resname'.

    mem_indx = numpy.array([i for i in range(len(resname)) \
                            if resname[i] == mem_resname], dtype = int)

    # Collect the index of the ions. Check if the atom residue name is any of the
    # elementes of the array 'ion_resname'.

    ion_indx = numpy.array([i for i in range(len(resname)) \
                            if resname[i] in ion_resname], dtype = int)

    if len(ion_indx) > 0:
        print('\nFATAL ERROR: The initial PDB file contains ions!\n')
        print('Please, remove the ions and restart the script!\n')
        sys.exit(1)

    # Collect the indexes of the protein atoms. The protein atoms are those atoms
    # which residue name does not belong to both elementes of 'mem_resname' or
    # 'mem_resname'.

    pro_indx = numpy.array([i for i in range(len(resname)) \
                            if (not resname[i] in ion_resname) \
                            and resname[i] != mem_resname], dtype = int)

    print('\nThe initial simulation box contains:\n')
    print(' -> '+str(len(pro_indx))+' protein atoms\n')
    print(' -> '+str(len(mem_indx))+' membrane atoms\n')

    grid_dimen = numpy.array([0.0, 0.0, 0.0], dtype = float)

    # Obtain the lattice parameters (in x, y, and z directions), and the 3D
    # positions of the minimum and maximum of the lattice.

    lattice, min_mem, max_mem = check_the_lattice_correctness(numpy, coord, mem_indx)

    # Compute the sizes of the membrane in x, y, and z domension.

    diff = max_mem - min_mem

    # Re-shape the box size with respect to the dimension of the box in x and y.

    box[0:2] = diff[0:2] + lattice[0]

    # Shift the coordinates in z-direction to bring the center of the membrane
    # to the center of the box.

    coord[:, 2] += box[2] / 2 - min_mem[2] - (max_mem[2] - min_mem[2]) / 2

    coord[:, 0:2] -= min_mem[0:2]

    # Shift the atom coordinates by 'shift_z' Angstroms:

    coord[:, 2] += shift_z

    # Compute the axual membrane thickness.

    mem_thickness = max_mem[2] - min_mem[2]

    # Compute the grid dimension (in A)

    grid_dimen[:] = [diff[0], diff[1], box[2]]

    print('The dimensions of the grid is:', ' x '.join([str(i) for i in grid_dimen]), '[A]')

    grid_nodes = numpy.array([int(i) for i in grid_dimen / grid_lattice])

    grid_lattice /= grid_nodes * grid_lattice / grid_dimen

    print('\nThe grid lattice parameters are:', ', '.join([str(i) for i in grid_lattice]), '[A]\n')

    # Create and initialize (later) 1D array of integers that contain the
    # type of the atom occupying given node.

    grid_nodes_cont_id = numpy.zeros(shape = (grid_nodes[0] + 1, \
                                              grid_nodes[1] + 1, \
                                              grid_nodes[2] + 1), \
                                              dtype = numpy.uint8)
    grid_nodes_cont_id[:, :, :] = 0

    # grid_nodes_cont_id codes:
    #
    #   0 - initialized
    #   1 - protein (regardless the position inside the box)
    #   2 - nodes next to the left electrode
    #   3 - nodes next to the right electrode
    #   4 - nodes inside the membrane
    #   5 - unoccupied node inside the left sub-volume
    #   6 - unoccupied node inside the left sub-volume

    # Generate the coordinates of the grid nodes. The coordinate components
    # in each direction (x, y, and z) are generated and stored in separate
    # arrays. That reduces significatly the number of stored numbers by
    # removing the repetitions.

    grid_nodes_coord = []

    # The operation bellow generates a list with the nodes x-coordinates
    # of grid nodes and append it to 'grid_nodes_coord':

    grid_nodes_coord += [numpy.arange(grid_nodes[0] + 1, \
                                      dtype = float) * grid_lattice [0]]

    # The operation bellow generates a list with the nodes y-coordinates
    # of grid nodes and append it to 'grid_nodes_coord':

    grid_nodes_coord += [numpy.arange(grid_nodes[1] + 1, \
                                      dtype = float) * grid_lattice [1]]

    # The operation bellow generates a list with the nodes z-coordinates
    # of grid nodes and append it to 'grid_nodes_coord':

    grid_nodes_coord += [numpy.arange(grid_nodes[2] + 1, \
                                      dtype = float) * grid_lattice [2]]

    # Mark all nodes occupied by prorein atoms:

    for i in pro_indx:

        t = [int(round(i)) for i in coord[i, :] / grid_lattice]

        grid_nodes_cont_id[t[0], t[1], t[2]] = 1

    # Mark all nodes in the void next to the left electrode:

    for i in numpy.where(grid_nodes_coord[2] <= grid_lattice[2]):

        grid_nodes_cont_id[:, :, i] = 2

    # Mark all nodes in the void next to the right electrode:

    for i in numpy.where(grid_nodes_coord[2] >= grid_nodes_coord[2][-1] - \
                                                grid_lattice[2]):

        grid_nodes_cont_id[:, :, i] = 3


    # The variables 'd_l' and 'd_r' are z-absolutes values of the lower
    # and upper limit

    d_l = box[2] / 2 - mem_thickness / 2 - d_ion_mem + shift_z

    d_r = box[2] / 2 + mem_thickness / 2 + d_ion_mem + shift_z

    for i in numpy.where(numpy.logical_and(grid_nodes_coord[2] >= d_l, \
                                           grid_nodes_coord[2] <= d_r)):

        grid_nodes_cont_id[:, :, i] = 4

    selection = numpy.where(grid_nodes_cont_id == 0)

    for i, j, k in zip(selection[0], selection[1], selection[2]):

        if grid_nodes_coord[2][k] > grid_lattice[2] and \
           grid_nodes_coord[2][k] < d_l :

            grid_nodes_cont_id[i, j, k] = 5

        elif grid_nodes_coord[2][k] > d_r and \
             grid_nodes_coord[2][k] < grid_nodes_coord[2][-1] - grid_lattice[2]:

            grid_nodes_cont_id[i, j, k] = 6

    return box, coord, grid_nodes_cont_id, grid_nodes_coord

