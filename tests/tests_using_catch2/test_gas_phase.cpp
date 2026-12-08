#if __has_include(<catch2/catch.hpp>)
#include <catch2/catch.hpp>
#else
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#endif

#include <sstream>
#include <string>
#include <utility>

#include <opm/simulators/geochemistry/Thermo/hkf.h>

#include "reference_results_eqsolver/EquilibriumTestCases/SetupAndRunEqsolver.hpp"

namespace {

/* NaHCO3 solution at 37 C, pH from charge balance, with a GAS_PHASE
 * (1 L gas per L water) holding one gas at a given initial pressure. */
struct HeadspaceCase: public GeoChemTestCase
{
    HeadspaceCase(std::string gas, double pressure_pa)
    : gas_(std::move(gas))
    , pressure_pa_(pressure_pa)
    {}

    std::string name() const override
    {
        return "gas_phase_headspace";
    }

    std::string getInputFileAsString() const override
    {
        std::ostringstream input;
        input << "Temp 37.0\nPres 1.0e5\n\ngeochem\n\n";
        input << "solution 0\npH 7.0 charge\nNa+ 0.05\nHCO3- 0.05\nCl- 0.002\ne- 1e-4\n/end\n\n";
        input << "GAS_PHASE\nvolume_frac 1.0\n" << gas_ << " " << pressure_pa_ << "\n/end\n\n";
        input << "/end";
        return input.str();
    }

    std::string gas_;
    double pressure_pa_;
};

double totalPressure(HeadspaceCase testcase)
{
    const auto results = gen_results_from_equilibrium_calculation(&testcase);
    return 1.0e5 * results.key_solution_properties_.at("Pressure[bar]");
}

} // namespace

TEST_CASE("Gas phase holds water vapour")
{
    const double p_sat = hkf().waterSaturationPressure(273.15 + 37.0);
    REQUIRE_THAT(p_sat, Catch::Matchers::WithinRel(6281.8, 1.0e-4));

    // H2O,g is added to every gas phase, and its pressure follows from
    // equilibrium with the water: a_w * Psat / fugacity coefficient, which is
    // within a few per mille of Psat for this dilute solution.
    //
    // CH4 is oxidised to HCO3- at these conditions, so the CH4 in the headspace
    // dissolves completely and only water vapour is left. Before the fix the
    // pressure went to zero and the water properties threw ("water is vapour").
    {
        double P = 0.0;
        REQUIRE_NOTHROW(P = totalPressure(HeadspaceCase("CH4,g", 1.0e4)));
        CHECK_THAT(P, Catch::Matchers::WithinRel(p_sat, 2.0e-3));
    }

    // CO2 partly dissolves (from 20 kPa to about 12 kPa). The total pressure is
    // the CO2 pressure plus the water vapour pressure.
    {
        double P = 0.0;
        REQUIRE_NOTHROW(P = totalPressure(HeadspaceCase("CO2,g", 2.0e4)));
        CHECK(P - p_sat > 5.0e3);
        CHECK(P - p_sat < 2.0e4);
    }

    // Water vapour listed by its nickname, H2O(g), is the same database row as
    // H2O,g, so it must not be added a second time.
    {
        double P = 0.0;
        REQUIRE_NOTHROW(P = totalPressure(HeadspaceCase("H2O(g)", 1.0e3)));
        CHECK_THAT(P, Catch::Matchers::WithinRel(p_sat, 2.0e-3));
    }
}
