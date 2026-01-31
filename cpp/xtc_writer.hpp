//!
//! XTC trajectory writer (C++ wrapper around xdrfile C; Fortran: xdr/xtcfile).
//! Author : Veselin Kolev <vesso.kolev@gmail.com>
//! License: GPLv2
//!
//! Appends frames (coordinates, box, time) to an XTC file for visualization.
//!

#ifndef XTC_WRITER_HPP
#define XTC_WRITER_HPP

#include <string>
#include <vector>
#include <array>

//! XTC file writer (Fortran: xtcfile type, write method).
class XtcWriter {
public:
  XtcWriter() : xd_(nullptr) {}
  ~XtcWriter() { close(); }
  void open(const std::string& path);
  void write(int natoms, int step, float time, const float box[3][3],
             const std::vector<std::array<float,3>>& coord, float prec = 1000.f);
  void close();
  bool is_open() const { return xd_ != nullptr; }
private:
  void* xd_;
};

#endif
