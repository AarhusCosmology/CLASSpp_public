#pragma once

#include <string>
#include <vector>

/** Read a file of two columns of numbers, a function to interpolate, into x and y (replacing what
 *  they held). A line that is not two numbers is an error, not the end of the table, and so are
 *  fewer than two lines. */
void ReadTwoColumns(const std::string& file, std::vector<double>& x, std::vector<double>& y);
