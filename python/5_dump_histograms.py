#!/usr/bin/env python3

import h5py
import numpy
import sys

folder = './'

h5py_inp_file = folder+'stats_out.hdf5'

hd5_obj = h5py.File(h5py_inp_file, 'r')

hist_bins = hd5_obj['hist_bins'].keys()

frame_group = []

subset_strings = ['energy', 'hist_n', 'hist_p', 'num_ions']

for name in hd5_obj:

    try:
        t = int(name)
        flag = True

    except:
        flag = False

    if flag:

        if sum([p in subset_strings for p in hd5_obj[name].keys()]) == 4:

           frame_group += [name]


len_ = [len(i) for i in frame_group]

if len_.count(len_[0]) == len(len_):

    frame_int = [int(i) for i in frame_group]

len_ = len_[0]

len_ = '{:0'+str(len_)+'}'

hist_bins =[i for i in hd5_obj['hist_bins']['hist_z']]


# Iterate over the frame strings:

frame_int = sorted(frame_int)

f_obj_e = open(folder+'/energies.txt', 'w')

f_obj_e.write('# \n')
f_obj_e.write('# NOTE: All energies given bellow are in RT units!\n')
f_obj_e.write('# \n')
f_obj_e.write('# Column descriptions:\n')
f_obj_e.write('# \n')
f_obj_e.write('#    Column 1: Frame number (number of successfully accepted proposals so far)\n')
f_obj_e.write('#    Column 2: Total energy\n')
f_obj_e.write('#    Column 3: Ion-Ion Coulomb short-range energy\n')
f_obj_e.write('#    Column 4: Ion-Ion Coulomb long-range energy\n')
f_obj_e.write('#    Column 5: Ion-Ion 12-6 LJ energy\n')
f_obj_e.write('#    Column 6: Ion-Protein Coulomb short-range energy\n')
f_obj_e.write('#    Column 7: Ion-Protein Coulomb long-range energy\n')
f_obj_e.write('#    Column 8: Ion-Protein 12-6 LJ energy\n')
f_obj_e.write('#    Column 8: Ion-Electrode interactions energy\n')
f_obj_e.write('# \n')

for i in range(len(frame_int)):

    str_ = '{:12d}'.format(frame_int[i])

    for p in [j for j in hd5_obj[len_.format(frame_int[i])][subset_strings[0]]]:

        str_ += ' '+'{:14.7e}'.format(p)

    f_obj_e.write(str_+'\n')

    print(frame_int[i])

f_obj_e.close()

f_obj_na = open('num_ions_per_sub_volume.txt', 'w')

for i in range(len(frame_int)):

    f_obj_h = open(folder+'/'+len_.format(frame_int[i])+'_hist.txt', 'w')

    hist_p = [j for j in hd5_obj[len_.format(frame_int[i])][subset_strings[1]]]

    hist_n = [j for j in hd5_obj[len_.format(frame_int[i])][subset_strings[2]]]

    for p, q, r in zip(hist_bins, hist_p, hist_n):

       str_ = '{:14.7e}'.format(p)+' '+'{:14.7e}'.format(q)+ '{:14.7e}'.format(r)

       f_obj_h.write(str_+'\n')

    f_obj_h.close()

    ave = hd5_obj[len_.format(frame_int[i])][subset_strings[3]]

    str_ = str(i) + ' '

    for j in ave:

       str_ += '{:12.5e}'.format(j) + ' '

    f_obj_na.write(str_ + '\n')

    print(frame_int[i])

f_obj_na.close()

hd5_obj.close()


