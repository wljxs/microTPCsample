#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"

#include <filesystem>
#include <iostream>

using namespace Garfield;

int main(int argc, char* argv[]) {
  if (argc > 1 && std::string(argv[1]) == "--help") {
    std::cout << "gas [new-output.gas]  Ar 95% / iC4H10 5%, 293.15 K, 1 atm" << std::endl;
    return 0;
  }
  const std::string output = argc > 1 ? argv[1] : "Ar_95_ic4h10_5.gas";
  if (std::filesystem::exists(output)) {
    std::cerr << "Output exists: " << output << std::endl;
    return 1;
  }
  const double pressure = 1 * AtmosphericPressure;
  const double temperature = 293.15;

  // Setup the gas.
  // MediumMagboltz gas("Xe",48.85,"Ne",48.85,"ic4h10",2.3);
  MediumMagboltz gas("Ar",95,"ic4h10",5);
  gas.SetTemperature(temperature);
  gas.SetPressure(pressure);

  // Set the field range to be covered by the gas table.
  const size_t nE = 20;
  const double emin = 100.;
  const double emax = 100000.;
  // Flag to request logarithmic spacing.
  constexpr bool useLog = true;
  gas.SetFieldGrid(emin, emax, nE, useLog);

  const int ncoll = 20;
  // Run Magboltz to generate the gas table.
  gas.GenerateGasTable(ncoll);
  // Save the table.
  return gas.WriteGasFile(output) ? 0 : 1;
}
