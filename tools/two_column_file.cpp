#include "two_column_file.h"

#include <cstdio>

#include "errors.h"

void ReadTwoColumns(const std::string& file, std::vector<double>& x, std::vector<double>& y) {
  FILE* input_file = fopen(file.c_str(), "r");
  class_test(input_file == nullptr, "Could not open file %s!", file.c_str());

  x.clear();
  y.clear();
  double x_row;
  double y_row;
  int status = fscanf(input_file, "%lf %lf", &x_row, &y_row);
  while (status == 2) {
    x.push_back(x_row);
    y.push_back(y_row);
    status = fscanf(input_file, "%lf %lf", &x_row, &y_row);
  }
  fclose(input_file);

  const int rows = static_cast<int>(x.size());
  class_test(status != EOF, "Line %d of %s is not two numbers", rows + 1, file.c_str());
  class_test(rows < 2,
             "%s has %d data row(s); need at least 2 for spline interpolation",
             file.c_str(),
             rows);
}
