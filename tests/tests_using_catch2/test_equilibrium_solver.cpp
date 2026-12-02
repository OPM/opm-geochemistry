#if __has_include(<catch2/catch.hpp>)
#include <catch2/catch.hpp>
#else
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#endif

#include <fstream>
#include <string>
#include <filesystem>
#include <sstream>
#include <opm/simulators/geochemistry/GeoChemIF.h>
#include <opm/simulators/geochemistry/Common/Constants.hpp>

#include "reference_results_eqsolver/EquilibriumTestCases/SetupAndRunEqsolver.hpp"
#include "reference_results_eqsolver/EquilibriumTestCases/RegisterEquilibriumTests.hpp"


/* Reads reference simulation data from a binary file. */
BasVecInfo getReferenceResults(GeoChemTestCase* testcase)
{
    const std::string archive_file = testcase->name() + ".cereal";

    BasVecInfo info_backup;
    std::ifstream cereal_infile(archive_file, std::ios::binary);
    cereal::BinaryInputArchive archive_infile(cereal_infile);
    archive_infile(info_backup);

    return info_backup;
}


TEST_CASE( "Test equilibrium solver") {

    static constexpr double abs_tolerance = 1.0e-5;
    // static constexpr double rel_tolerance = 1.0e-3;

    auto testFactory = EquilibriumTestCaseFactory();
    const auto& all_tests = testFactory.getAllEquilibriumTestCases();

    for(std::size_t i=0; i < all_tests.size(); ++i)
    {
        GeoChemTestCase* current_test = all_tests[i].get();

        std::cout << current_test->name() << "\n";
        std::filesystem::path cwd = std::filesystem::current_path();
        std::cout << "Current working directory: " << cwd << '\n';
        const auto reference_results = getReferenceResults(current_test);
        const auto eq_sol_results = gen_results_from_equilibrium_calculation(current_test);

        const auto reference_solution_props = reference_results.key_solution_properties_;
        for(auto const& [key, value]: eq_sol_results.key_solution_properties_){
            auto it = reference_solution_props.find(key);
            if(it != reference_solution_props.end()){
                const auto expected_value = it->second;
                CHECK_THAT(value, Catch::Matchers::WithinAbs(expected_value, abs_tolerance));
                // CHECK_THAT(value, Catch::Matchers::WithinRel(expected_value, rel_tolerance));
            }
        }

        const auto reference_species_data = reference_results.species_properties_;
        for(auto const& [key, value]: eq_sol_results.species_properties_){
            auto it = reference_species_data.find(key);
            if(it != reference_species_data.end()){
                const auto expected_value = it->second;
                if(std::fabs(value-expected_value) > abs_tolerance){
                    std::cout << "Key=(" << key.first << ", " << key.second << ")";
                    std::cout << ", Value=" << value << ", expected=" << expected_value << ".\n";
                }
                CHECK_THAT(value, Catch::Matchers::WithinAbs(expected_value, abs_tolerance));
                // CHECK_THAT(value, Catch::Matchers::WithinRel(expected_value, rel_tolerance));
            }
        }
    }

}

/* NaCl solution for the density tests below. */
struct NaClDensityCase: public GeoChemTestCase
{
    explicit NaClDensityCase(double molality, double T_celsius=25.0, double P_pascal=1.0e5)
    : molality_(molality)
    , T_celsius_(T_celsius)
    , P_pascal_(P_pascal)
    {}

    std::string name() const override
    {
        return "nacl_density";
    }

    std::string getInputFileAsString() const override
    {
        std::ostringstream input;
        input << "Temp " << T_celsius_ << "\n";
        input << "Pres " << P_pascal_ << "\n";
        input << "equilibrate 1\n\ngeochem\n\nsolution 0\npH 7\n";
        input << "Na " << molality_ << "\n";
        input << "Cl " << molality_ << "\n";
        input << "/end\n\n/end";
        return input.str();
    }

    double molality_;
    double T_celsius_;
    double P_pascal_;
};

double solutionDensity(GeoChemTestCase* testcase)
{
    const auto results = gen_results_from_equilibrium_calculation(testcase);
    return results.key_solution_properties_.at("Solution_density");
}

TEST_CASE("Solution density at different salinities")
{
    // Dilute limit: the solution density reduces to the pure-water density
    {
        NaClDensityCase dilute(1.0e-6);
        const auto results = gen_results_from_equilibrium_calculation(&dilute);
        const double rho_w = results.key_solution_properties_.at("Water_density");
        const double rho = results.key_solution_properties_.at("Solution_density");

        CHECK_THAT(rho_w, Catch::Matchers::WithinRel(997.047, 1.0e-3));
        CHECK_THAT(rho, Catch::Matchers::WithinRel(rho_w, 1.0e-4));
    }

    // Measured NaCl solution densities at 25 C / 1 bar (CRC handbook). The
    // HKF standard molal volumes ignore the excess volume of mixing, so the
    // deviation grows with molality; the tolerances reflect that.
    {
        NaClDensityCase molal_1(1.0);
        CHECK_THAT(solutionDensity(&molal_1), Catch::Matchers::WithinRel(1036.0, 1.0e-2));
    }
    {
        NaClDensityCase molal_4(4.0);
        CHECK_THAT(solutionDensity(&molal_4), Catch::Matchers::WithinRel(1139.5, 3.0e-2));
    }

    // Elevated temperature and pressure (1 molal, 200 C, 500 bar): water
    // expands much more than the salt contribution, so the brine stays
    // denser than pure water while both drop well below the 25 C value.
    {
        NaClDensityCase hot(1.0, 200.0, 5.0e7);
        const auto results = gen_results_from_equilibrium_calculation(&hot);
        const double rho_w = results.key_solution_properties_.at("Water_density");
        const double rho = results.key_solution_properties_.at("Solution_density");

        CHECK(rho > rho_w);
        CHECK(rho < 1000.0);
        CHECK(rho > 900.0);
    }
}

/* Carbonate mineral with a CO2 gas phase (regression test for lost gas carbon).
 *
 * 50 mM NaHCO3, 1 mM divalent metal, 2 mM Cl-, 37 C, pH from charge balance,
 * a carbonate mineral in EQUILIBRIUM_PHASES and a GAS_PHASE with 20 kPa CO2
 * (1 L gas per L water). The metal is either a database basis species (Ca+2)
 * or a user-defined copy (Cad+2, Fed+2). A user-defined basis species is
 * appended to the basis, so the mineral is switched on HCO3- instead of the
 * metal. Before the fix, the CO2 in the gas phase was then dropped from the
 * carbon balance of the switched basis species, so carbon was created. */
struct CarbonateGasCase: public GeoChemTestCase
{
    CarbonateGasCase(std::string name, std::string metal, std::string mineral, bool with_gas)
    : name_(std::move(name))
    , metal_(std::move(metal))
    , mineral_(std::move(mineral))
    , with_gas_(with_gas)
    {}

    std::string name() const override
    {
        return name_;
    }

    std::string getInputFileAsString() const override
    {
        std::ostringstream input;
        input << R"""(Temp 37.0
Pres 1.0e5

BASIS_SPECIES
Fed+2 4 55.847 /HKF -21870 -22050 -25.3 -0.7867 -9.6969 9.5479 -2.378 14.786 -4.6437 1.4382/
Cad+2 6 40.08 /HKF -132120 -129800 -13.5 -0.1947 -7.252 5.2966 -2.4792 9 -2.522 1.2366/
/end

MINERAL_PHASES
SIDERITEd = Fed+2 + HCO3- - H+ /ANA 29.378 -0.73 0 0 0 0/
CALd = Ca+2 + HCO3- - H+ /ANA 36.934 1.67 0 0 0 0/
CALCITEd = Cad+2 + HCO3- - H+ /ANA 36.934 1.67 0 0 0 0/
/end

geochem

solution 0
pH 7.0 charge
Na+ 0.05
HCO3- 0.05
)""";
        input << metal_ << " 0.001\n";
        input << "Cl- 0.002\n/end\n\n";
        input << "equilibrium_phases\n" << mineral_ << " 1 0\n/end\n\n";
        if (with_gas_)
        {
            input << "GAS_PHASE\nvolume_frac 1.0\nCO2,g 20000.0\n/end\n\n";
        }
        input << "/end";
        return input.str();
    }

    std::string name_;
    std::string metal_;
    std::string mineral_;
    bool with_gas_;
};

struct CarbonBalance
{
    double pH;
    double p_CO2;    // [Pa], 0 without gas phase
    double c_gas;    // [mol/L water]
    double c_min;    // [mol/L water], carbon in the mineral (1:1 with the metal)
    double error;    // [mol/L water], carbon input minus carbon found
};

CarbonBalance carbonBalance(const CarbonateGasCase& testcase)
{
    CarbonateGasCase tc = testcase;
    const auto res = gen_results_from_equilibrium_calculation(&tc);
    const auto& sp = res.species_properties_;

    CarbonBalance cb{};
    cb.pH = res.key_solution_properties_.at("pH");

    const auto it = sp.find({"CO2,g", "partial_pressure"});
    cb.p_CO2 = (it != sp.end()) ? it->second : 0.0;

    // Ideal gas, 1 L gas per L water
    const double T = 273.15 + 37.0;
    cb.c_gas = cb.p_CO2 * 1.0e-3 / (PhysicalConstants::IdealGasConstant * T);

    const auto& m = testcase.metal_;
    cb.c_min = sp.at({m, "c_tot"}) - sp.at({m, "c_tot_aq"});

    const double c_lost_from_water = sp.at({"HCO3-", "c_tot"}) - sp.at({"HCO3-", "c_tot_aq"});
    cb.error = c_lost_from_water - cb.c_gas - cb.c_min;
    return cb;
}

TEST_CASE("Carbon balance with a carbonate mineral and a CO2 gas phase")
{
    // The bug produced an error equal to all the gas carbon, about 1.4e-2 mol/L.
    // A correct solution gives an error of about 1e-5 mol/L: the solver converges
    // the residuals to about 1e-6 mol/L, and the gas carbon here is computed as
    // an ideal gas, p/(RT), while the solver uses p/(ZRT) with the Peng-Robinson
    // Z factor (a difference of about 1e-3 relative).
    static constexpr double c_tolerance = 5.0e-5;

    const CarbonateGasCase ca_cald     ("ca_cald_gas",      "Ca+2",  "CALd",      true);
    const CarbonateGasCase cad_calcited("cad_calcited_gas", "Cad+2", "CALCITEd",  true);
    const CarbonateGasCase fe_siderite ("fe_sid_gas",       "Fed+2", "SIDERITEd", true);
    const CarbonateGasCase fe_sid_nogas("fe_sid_nogas",     "Fed+2", "SIDERITEd", false);

    const auto ref = carbonBalance(ca_cald);
    const auto cad = carbonBalance(cad_calcited);
    const auto fe  = carbonBalance(fe_siderite);
    const auto fe0 = carbonBalance(fe_sid_nogas);

    for (const auto* cb : {&ref, &cad, &fe, &fe0})
    {
        CHECK_THAT(cb->error, Catch::Matchers::WithinAbs(0.0, c_tolerance));
        CHECK(cb->c_min > 0.0);   // the mineral precipitates
    }

    // CO2 dissolves into the NaHCO3 solution: well below the 20 kPa input
    // (the bug gave about 35 kPa).
    for (const auto* cb : {&ref, &cad, &fe})
    {
        CHECK(cb->p_CO2 > 5.0e3);
        CHECK(cb->p_CO2 < 1.6e4);
    }

    // CALCITEd on Cad+2 is the same reaction as CALd on Ca+2. Cad+2 has no
    // aqueous complexes, so the results are close but not identical.
    CHECK_THAT(cad.pH, Catch::Matchers::WithinAbs(ref.pH, 0.01));
    CHECK_THAT(cad.p_CO2, Catch::Matchers::WithinRel(ref.p_CO2, 0.02));
}
