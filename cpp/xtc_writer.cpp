//!
//! XTC trajectory writer implementation (C++ port of xdrfort/xdr.F90, using xdrfile C).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!

#include "xtc_writer.hpp"
#include <stdexcept>
#include <iostream>

extern "C" {
#include "xdrfile.h"
#include "xdrfile_xtc.h"
}

void XtcWriter::open(const std::string& path) {
  close();
  XDRFILE* xd = xdrfile_open(path.c_str(), "w");
  if (!xd) throw std::runtime_error("XTC: cannot open " + path + " for writing");
  xd_ = xd;
  std::cerr << " Open " << path << " for writing.\n";
}

// -----------------------------------------------------------------------------
// write: append one frame (coordinates, box, time) to the XTC file (Fortran: xtc_out%write).
// -----------------------------------------------------------------------------
void XtcWriter::write(int natoms, int step, float time, const float box[3][3],
                      const std::vector<std::array<float,3>>& coord, float prec) {
  if (!xd_) return;
  std::vector<float> x(natoms * 3);
  for (int i = 0; i < natoms; ++i)
    for (int d = 0; d < 3; ++d)
      x[i * 3 + d] = coord[i][d];
  matrix box_c;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) box_c[i][j] = box[i][j];
  int ret = write_xtc(static_cast<XDRFILE*>(xd_), natoms, step, time, box_c, reinterpret_cast<rvec*>(x.data()), prec);
  if (ret != exdrOK) std::cerr << "XTC write_xtc returned " << ret << std::endl;
}

void XtcWriter::close() {
  if (xd_) {
    xdrfile_close(static_cast<XDRFILE*>(xd_));
    xd_ = nullptr;
  }
}
