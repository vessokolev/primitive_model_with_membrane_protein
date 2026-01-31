def correct_box_with_respect_to_membrane_pbc(numpy, box, mem_coord):

   mem_lattice = numpy.zeros(2, dtype = numpy.float64)

   print('\nComputing the initial guess of the membrane lattice parameters (this might take a while) ...\n')

   for i in range(len(mem_coord) - 1):
      for j in range(i + 1, len(mem_coord)):
         delta = abs(mem_coord[i, 0:2] - mem_coord[j, 0:2])
         if delta[0] > 0.0:
            mem_lattice[0] = delta[0]
         if delta[1] > 0.0:
            mem_lattice[1] = delta[1]
         if mem_lattice[0] > 0.0 and mem_lattice[1] > 0.0:
            break
      if mem_lattice[0] > 0.0 and mem_lattice[1] > 0.0:
         break

   print('\nOK\n')

   print('\nAnalyzing the membrane lattice to obtain the lattice parameters (this might take a while) ...\n')

   for i in range(len(mem_coord) - 1):
      for j in range(i + 1, len(mem_coord)):
         delta = abs(mem_coord[i, 0:2] - mem_coord[j, 0:2])
         if delta[0] > 0.0 and delta[0] < mem_lattice[0]:
            mem_lattice[0] = delta[0]
         if delta[1] > 0.0 and delta[1] < mem_lattice[1]:
            mem_lattice[1] = delta[1]

   print('OK\n')

   print('\nCorrecting the box sizes in x and y direction with respect to the newly obtained membrane lattice parameters ...\n')

   box[0] += mem_lattice[0]
   box[1] += mem_lattice[1]

   print('OK\n')

   return box


def create_table_atoms(cursor, nodes):

   query='CREATE TABLE atoms(id INTEGER PRIMARY KEY AUTOINCREMENT, x REAL, y REAL, z REAL, excl INT DEFAULT 0)'
   cursor.execute(query)

   for i in nodes[0]:
      for j in nodes[1]:
         for z in nodes[2]:
            query = 'INSERT INTO atoms(x,y,z) VALUES(?,?,?)'
            cursor.execute(query, (i, j, z, ))

   query = 'CREATE INDEX x_indx ON atoms(x)'
   cursor.execute(query)

   query = 'CREATE INDEX y_indx ON atoms(y)'
   cursor.execute(query)

   query = 'CREATE INDEX z_indx ON atoms(z)'
   cursor.execute(query)

   query = 'CREATE INDEX excl_indx ON atoms(excl)'
   cursor.execute(query)

   return None


def select_ion_nodes_left(cursor, numpy, coord, mem_ll, d_ion_ion):

   d_ion_ion *= d_ion_ion

   for i in numpy.where(coord[:,2] < mem_ll)[0]:

      query = 'SELECT id FROM (SELECT * FROM atoms WHERE (x>? AND x<?) AND (y>? AND y<?) AND (z>? AND z<?)) WHERE (x-?)*(x-?)+(y-?)*(y-?)+(z-?)*(z-?)<=?'

      cursor.execute(query, (coord[i, 0] - d_ion_ion, \
                             coord[i, 0] + d_ion_ion, \
                             coord[i, 1] - d_ion_ion, \
                             coord[i, 1] + d_ion_ion, \
                             coord[i, 2] - d_ion_ion, \
                             coord[i, 2] + d_ion_ion, \
                             coord[i, 0], coord[i, 0], \
                             coord[i, 1], coord[i, 1], \
                             coord[i, 2], coord[i, 2], \
                             d_ion_ion, ))

      for j in cursor.fetchall():

         for q in j:

            query = 'UPDATE atoms SET excl=1 WHERE id=?'

            cursor.execute(query, (q, ))

   return None


def select_ion_nodes_right(cursor, numpy, coord, mem_ul, d_ion_ion):

   d_ion_ion *= d_ion_ion

   for i in numpy.where(coord[:, 2] > mem_ul)[0]:

      query = 'SELECT id FROM (SELECT * FROM atoms WHERE (x>? AND x<?) AND (y>? AND y<?) AND (z>? AND z<?)) WHERE (x-?)*(x-?)+(y-?)*(y-?)+(z-?)*(z-?)<=?'
      cursor.execute(query, (coord[i, 0] - d_ion_ion, \
                             coord[i, 0] + d_ion_ion, \
                             coord[i, 1] - d_ion_ion, \
                             coord[i, 1] + d_ion_ion, \
                             coord[i, 2] - d_ion_ion, \
                             coord[i, 2] + d_ion_ion, \
                             coord[i, 0], coord[i, 0], \
                             coord[i, 1], coord[i, 1], \
                             coord[i, 2], coord[i, 2], \
                             d_ion_ion, ))

      for j in cursor.fetchall():
         for q in j:
            query = 'UPDATE atoms SET excl=1 WHERE id=?'
            cursor.execute(query, (q, ))

   return None


def generate_ion_positions(nodes, coord, num_ions, mem_ll, mem_ul, d_ion_ion, d_ion_ele):

   import numpy
   import random
   import sqlite3
   import sys

   print('\nInserting the nodes of the ion grid into SQLite database and grid nodes (this might take a while) ...\n')

   # Create memory database:
   connection = sqlite3.connect(':memory:')
   cursor = connection.cursor()

   # Create the table atoms and the supporting index tables:
   create_table_atoms(cursor, nodes)

   print('OK\n')
   print('\nSelecting the grid nodes which are not in collision with any of the protein atoms in the left sub volume ...\n')

   select_ion_nodes_left(cursor, numpy, coord, mem_ll, d_ion_ion)

   print('OK\n')

   # Get the id indexes of the free nodes:
   query = 'SELECT x,y,z FROM atoms WHERE excl=0'
   cursor.execute(query)
   indx = [i for i in cursor.fetchall()]
   num_free_nodes = len(indx)

   if num_free_nodes < num_ions[0]:
      print('\nFATAL ERROR: No enough free grids nodes have been found in the grid built inside the left sub volume!\n')
      sys.exit(1)

   # Generate a population of random integers between [0,len(indx)) and select num_ions elements of the list indx:
   popl = random.sample(range(num_free_nodes), num_ions[0])

   ions_left_coord = numpy.zeros(shape = (num_ions[0], 3), dtype = numpy.float64)

   counter = 0

   for i in popl:
      ions_left_coord[counter, 0] = indx[i][0]
      ions_left_coord[counter, 1] = indx[i][1]
      ions_left_coord[counter, 2] = indx[i][2]
      counter += 1

   # Restore the values of excl column:
   query = 'UPDATE atoms SET excl=0'
   cursor.execute(query)

   # Shift the grid from the left to the right sub volume:
   query = 'UPDATE atoms SET z=z+?'
   cursor.execute(query, (mem_ul - d_ion_ele, ))

   print('\nSelecting the grid nodes which are not in collision with any of the protein atoms in the right sub volume ...\n')

   select_ion_nodes_right(cursor, numpy, coord, mem_ul, d_ion_ion)

   # Get the id indexes of the free nodes:
   query = 'SELECT x,y,z FROM atoms WHERE excl=0'
   cursor.execute(query)
   indx = [i for i in cursor.fetchall()]
   num_free_nodes = len(indx)

   if num_free_nodes < num_ions[1]:
      print('\nFATAL ERROR: No enough free grids nodes have been found in the grid built inside the right sub volume!\n')
      sys.exit(1)

   # Generate a population of random integers between [0,len(indx)) and select num_ions elements of the list indx:
   popl = random.sample(range(num_free_nodes), num_ions[1])

   ions_right_coord = numpy.zeros(shape = (num_ions[1], 3), dtype = numpy.float64)

   counter = 0

   for i in popl:
      ions_right_coord[counter, 0] = indx[i][0]
      ions_right_coord[counter, 1] = indx[i][1]
      ions_right_coord[counter, 2] = indx[i][2]
      counter += 1

   print('OK\n')

   connection.close()

   return ions_left_coord, ions_right_coord


# HANDLING THE ATOMIC CHARGES

def read_atomic_charges(inp_file):

   # Reading the atomic charges stored in 'inp_file':

   charges = {}

   with open(inp_file, 'r') as f_obj:
      for line in f_obj:
         line_list = line.rstrip().split()
         if len(line_list) >= 2:
            flag = True
            try:
               anum = int(line_list[0])
               acrg = float(line_list[1])
            except:
               flag = False
            if flag:
               charges[anum] = acrg

   return charges



# HANDLING PDB

def parse_input_pdb(numpy, inp_pdb, lj_params, lj_param_file, charges):

   lj_sigma = []
   lj_epsilon = []
   a_charge = []

   mem_cur = numpy.zeros(3, dtype = numpy.float64)

   mem_ll = numpy.zeros(3, dtype = numpy.float64)

   mem_ul = numpy.zeros(3, dtype = numpy.float64)

   coord = []

   mem_coord = []

   flag = True

   with open(inp_pdb, 'r') as f_obj:

      for line in f_obj:

         if line[0:6] == 'ATOM  ':

            resname = line[17:20]

            if resname != 'MEB':

               anum = int(line[6:11])

               aname = line[12:16].split()[0]

               if not aname in lj_params:

                  print('\nFATAL ERROR: Cannot assign non-bonded interaction parameters ' + \
                        'to the atoms with name "' + aname + '". Check in the database and ' + \
                        'supply there the missing Lennard-Jones parameters! Hint: The ' + \
                        'database is located in the file ' + lj_param_file + '.\n')

                  sys.exit(1)

               if not anum in charges:
                  print('The atom serial ' + aname + ' has not been asigned atomic charge!')
                  sys.exit(1)
               lj_sigma.append(lj_params[aname][0])
               lj_epsilon.append(lj_params[aname][1])
               a_charge.append(charges[anum])
               coord.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            else:
               mem_cur[0] = numpy.float64(line[30:38])
               mem_cur[1] = numpy.float64(line[38:46])
               mem_cur[2] = numpy.float64(line[46:54])
               mem_coord.append([mem_cur[0], mem_cur[1], mem_cur[2]])
               a_charge.append(0.0)
               if flag:
                  for i in range(3):
                     mem_ll[i] = mem_cur[i]
                  flag = False
               else:
                  for i in range(3):
                     if mem_cur[i] < mem_ll[i]:
                        mem_ll[i] = mem_cur[i]
                     if mem_cur[i] > mem_ul[i]:
                        mem_ul[i] = mem_cur[i]

   lj_sigma = numpy.array(lj_sigma, dtype = numpy.float64)
   lj_epsilon = numpy.array(lj_epsilon, dtype = numpy.float64)
   a_charge = numpy.array(a_charge, dtype = numpy.float64)
   coord = numpy.array(coord, dtype = numpy.float64)
   mem_coord = numpy.array(mem_coord, dtype = numpy.float64)

   box = numpy.zeros(3, dtype = numpy.float64)
   box[0:2] = mem_ul[0:2] - mem_ll[0:2]

   return box, coord, mem_coord, a_charge, lj_sigma, lj_epsilon, mem_ll, mem_ul


def write_pdb_cryst1(f_obj, box, alpha_beta_gamma, space_group, z_value):

   str_ = \
         'CRYST1' + \
         '{:9.3f}'.format(box[0]) + \
         '{:9.3f}'.format(box[1]) + \
         '{:9.3f}'.format(box[2]) + \
         '{:7.2f}'.format(alpha_beta_gamma[0]) + \
         '{:7.2f}'.format(alpha_beta_gamma[1]) + \
         '{:7.2f}'.format(alpha_beta_gamma[2]) + \
         '{:10s}'.format(space_group) + \
         '{:4d}'.format(z_value) + \
         '\n'

   f_obj.write(str_)

   return None


def write_pdb_protein_atoms(inp_pdb, f_obj, shift):

   final_anum = 0
   final_resnum = 0

   with open(inp_pdb, 'r') as f_obj_ro:
      for line in f_obj_ro:
         if line[0:6] == 'ATOM  ':
            str_ = line[0:30]
            x = float(line[30:38]) - shift[0]
            y = float(line[38:46]) - shift[1]
            z = float(line[46:54]) - shift[2]
            f_obj.write(str_ + '{:8.3f}'.format(x) + '{:8.3f}'.format(y) + '{:8.3f}'.format(z) + '\n')
            if int(line[6:11]) > final_anum:
               final_anum = int(line[6:11])
            if int(line[22:26]) > final_resnum:
               final_resnum = int(line[22:26])

   final_anum += 1
   final_resnum += 1

   return final_anum, final_resnum


def append_ions_to_pdb(f_obj, num_NA_ions, coord, start_anum, start_resnum):

   counter = 1

   for i in coord:

      if counter > num_NA_ions:
         atomname = 'CL'
      else:
         atomname = 'NA'

      str_ = \
            'ATOM  ' + \
            '{:5d}'.format(start_anum) + \
            ' ' + \
            '{:<4s}'.format(atomname) + \
            ' ' + \
            '{:3s}'.format(atomname) + \
            '  ' + \
            '{:4d}'.format(start_resnum) + \
            '    ' + \
            '{:8.3f}'.format(i[0]) + \
            '{:8.3f}'.format(i[1]) + \
            '{:8.3f}'.format(i[2]) + \
            '\n'
 
      f_obj.write(str_)

      counter += 1
      start_anum += 1
      start_resnum += 1

   return start_anum, start_resnum


def write_out_pdb(inp_pdb, out_pdb, box, alpha_beta_gamma, space_group, z_value, shift, num_NA, ions_coord):

   f_obj_w = open(out_pdb,'w')

   write_pdb_cryst1(f_obj_w, box, alpha_beta_gamma, space_group, z_value)
   max_anum,max_resnum = write_pdb_protein_atoms(inp_pdb, f_obj_w, shift)

   for i in range(2):
      max_anum, max_resnum = append_ions_to_pdb(f_obj_w, num_NA[i], ions_coord[i], max_anum, max_resnum)

   f_obj_w.close()

   return None


# LOADING LENNARD-JONES PARAMETERS DATABASE.

def load_lj_parameters(lj_param_file):

   param = {}

   with open(lj_param_file, 'r') as f_obj:
      for line in f_obj:
         tmp = line.rstrip().split()
         if len(tmp) == 3:
            if len(tmp[0]) <= 4:
               try:
                  param[tmp[0]] = [float(tmp[1]), float(tmp[2])]
               except:
                  pass

   return param

