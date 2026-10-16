// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2025 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/
#ifndef GEOCHEMISTRY_MODEL_HPP
#define GEOCHEMISTRY_MODEL_HPP

#include <dune/common/fvector.hh>
#include <dune/common/timer.hh>
#include <dune/grid/common/gridenums.hh>
#include <dune/grid/common/partitionset.hh>
#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/bvector.hh>
#include <dune/istl/operators.hh>
#include <dune/istl/preconditioners.hh>
#include <dune/istl/scalarproducts.hh>
#include <dune/istl/solvers.hh>
#if HAVE_MPI
#include <dune/istl/owneroverlapcopy.hh>
#include <dune/istl/schwarz.hh>
#endif

#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Geochemistry/GenericSpeciesConfig.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTracerProperties.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/utility/ElementChunks.hpp>

#include <opm/models/parallel/threadmanager.hpp>
#include <opm/models/utils/propertysystem.hh>

#include <opm/simulators/flow/GeochemistryModelParameters.hpp>
#include <opm/simulators/geochemistry/OpmGeoChemInterface.hpp>
#include <opm/simulators/linalg/FlexibleSolver.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/ilufirstelement.hh>
#include <opm/simulators/linalg/matrixblock.hh>
#include <opm/simulators/utils/UpwindTransportSolver.hpp>
#include <opm/simulators/utils/VectorVectorDataHandle.hpp>
#include <opm/simulators/wells/WellTracerRate.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Opm {

template <class TypeTag>
class GeochemistryModel
{
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using Grid = GetPropType<TypeTag, Properties::Grid>;
    using GridView = GetPropType<TypeTag, Properties::GridView>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;

    using CartesianIndexMapper = Dune::CartesianIndexMapper<Grid>;
    using SpeciesVector = Dune::BlockVector<Scalar>;
    using TransportMatrix = Dune::BCRSMatrix<MatrixBlock<Scalar, 1, 1>>;
    using TransportVector = Dune::BlockVector<Dune::FieldVector<Scalar, 1>>;

    enum { waterPhaseIdx = FluidSystem::waterPhaseIdx };

    static constexpr int maxNumSubsteps = 100;
    static constexpr Scalar tolSat = 1e-6;
    static constexpr Scalar minSatInitial = 0.1;

    // Iterations and relative tolerance of the implicit transport between the ranks
    static constexpr int maxOverlapIterations = 100;
    static constexpr Scalar overlapTolerance = 1.0e-8;

    // Gauss-Seidel, reorder solver settings
    static constexpr UpwindTransportSettings reorderSettings {.relTolerance = 1.0e-8,
                                                              .maxIterations = 1000};

    // Settings for the ISTL solver in implicit transport
    static constexpr Scalar istlTolerance = 1.0e-8;
    static constexpr int istlMaxIterations = 200;

    enum class TransportSolver : std::uint8_t {
        Explicit, //!< Explicit upwind with substeps
        Reorder, //!< Implicit upwind, solved cell by cell in the order of the flow
        Istl //!< Implicit upwind, solved with Dune-ISTL BiCGSTAB and ILU0
    };
    struct WellSource
    {
        std::vector<Scalar> speciesInjectionRate; //!< Species amount injected per time
        Scalar waterInjectionRate {0}; //!< Water injected per time
        Scalar waterProductionRate {0}; //!< Water produced per time
    };
    struct ProducerConnection
    {
        std::size_t wellSeqIndex; //!< Sequence index of the well
        std::size_t cell; //!< Cell of the connection
        Scalar rate; //!< Water rate of the connection
        int segment; //!< Segment of the connection for a multisegment well, otherwise -1
    };
    struct FaceFlux
    {
        unsigned neighbour; //!< Cell on the other side of the face
        Scalar flux; //!< Water flux out of the cell, in surface volume per time
        bool isUp; //!< True if the cell itself is upstream
    };
    struct Timing
    {
        double total = 0.0; //!< All of beginTimeStep() and endTimeStep()
        double transportSetup = 0.0; //!< Well terms, fluxes, volumes and number of substeps
        double transportUpdate = 0.0; //!< Upwind update of the species, explicit solver
        double assembly = 0.0; //!< Matrix and right-hand sides, implicit solvers
        double linearSolve = 0.0; //!< Solves and iterations between the ranks, implicit solvers
        double chemistry = 0.0; //!< Geochemistry solves, including the initial equilibration
    };
    struct IstlResult
    {
        bool converged = true; //!< True if the solver converged for all species
        int iterations = 0; //!< Summed over the species
        int maxIterations = 0; //!< Largest number of iterations of a species
    };

public:
    /*!
    * \brief Constructor
    *
    * \param simulator Reference to simulator object
    */
    explicit GeochemistryModel(Simulator& simulator)
        : simulator_ (simulator)
        , eclState_  (simulator.vanguard().eclState())
        , cartMapper_(simulator.vanguard().cartesianIndexMapper())
        , element_chunks_(simulator.gridView(), Dune::Partitions::all, ThreadManager::maxThreads())
        , transportSolver_(parseTransportSolver_(param_.transport_solver_))
    {}

    /*!
     * \brief Register runtime parameters
     */
    static void registerParameters()
    {
        GeochemistryModelParameters<Scalar>::registerParameters();
    }

    /*!
    * \brief Initialize geochemistry model
    *
    * Initialize the geochemistry solver and concentration vectors
    */
    void init()
    {
        // Return if GEOCHEM is not activated
        const auto& geochem = eclState_.runspec().geochem();
        if (!geochem.enabled()) {
            return;
        }

        // Get transported species names
        const auto& species = eclState_.species();
        speciesNames_.reserve(species.size());
        std::ranges::transform(species, std::back_inserter(speciesNames_),
                               [] (const auto& item) { return item.name; } );

        // Get mineral names
        const auto& mineral = eclState_.mineral();
        if (!mineral.empty()) {
            mineralNames_.reserve(mineral.size());
            std::ranges::transform(mineral, std::back_inserter(mineralNames_),
                                   [] (const auto& item) { return item.name; } );
        }

        // Get ion exchange names
        const auto& ion_exchange = eclState_.ionExchange();
        if (!ion_exchange.empty()) {
            ionExNames_.reserve(ion_exchange.size());
            std::ranges::transform(ion_exchange, std::back_inserter(ionExNames_),
                                   [] (const auto& item) { return item.name; } );
        }

        // Initialize interface to geochemistry solver
        const auto& file_name = geochem.geochem_file_name();
        std::pair<double, double> tol =
                std::make_pair<double, double>(geochem.mbal_tol(), geochem.ph_tol());
        bool charge_balance = geochem.charge_balance();
        int splay_tree_resolution = geochem.splay_tree_resolution();
        geoChemInterface_ = std::make_shared<OpmGeoChemInterface>();
        geoChemInterface_->initialize_from_opm_deck(file_name,
                                                    speciesNames_,
                                                    mineralNames_,
                                                    ionExNames_,
                                                    charge_balance,
                                                    tol,
                                                    splay_tree_resolution);

        // Minerals and ion exchangers must be the same in the deck and the geochemistry solver
        if (geoChemInterface_->numberOfMinerals() != numMinerals()) {
            throw std::runtime_error(
                fmt::format("The geochemistry solver has {} minerals, but {} are given by the "
                            "MINERAL keyword in the deck.",
                            geoChemInterface_->numberOfMinerals(),
                            numMinerals()));
        }
        // The solver orders minerals differently from the deck, hence an index mapping is needed
        deckToSolverMineral_ = geoChemInterface_->mineral_index_map(mineralNames_);
        if (geoChemInterface_->numberOfIonExchange() != numIonEx()) {
            throw std::runtime_error(
                fmt::format("The geochemistry solver has {} ion exchange species, but {} are given "
                            "by the IONEX keyword in the deck.",
                            geoChemInterface_->numberOfIonExchange(),
                            numIonEx()));
        }

        // Initialize species independent vectors
        const std::size_t numGridDof = simulator_.model().numGridDof();
        pH_.resize(numGridDof, 7.0);
        sigma_.resize(numGridDof, 0.0);
        psi_.resize(numGridDof, 0.0);
        vol1_.resize(numGridDof);
        volumeNew_.resize(numGridDof);
        faceFluxes_.resize(numGridDof);

        // Fill in species concentrations
        const std::size_t nSpecies = numSpecies();
        concentration_.resize(nSpecies);
        concentrationInitial_.resize(nSpecies);
        Cads_.resize(nSpecies);
        concentrationNext_.resize(nSpecies);
        for (std::size_t speciesIdx = 0; speciesIdx < nSpecies;  ++speciesIdx) {
            const auto& single_species = species[speciesIdx];
            concentration_[speciesIdx].resize(numGridDof);
            concentrationInitial_[speciesIdx].resize(numGridDof);
            Cads_[speciesIdx].resize(numGridDof);
            concentrationNext_[speciesIdx].resize(numGridDof);

            // Initial concentration for species
            setInitialConcentrations_(single_species, concentration_[speciesIdx]);
        }

        // Initialize mineral concentrations
        const std::size_t nMin = geoChemInterface_->numberOfMinerals();
        if (nMin > 0) {
            Cmin_.resize(nMin);
            minWt_.resize(nMin);
            for (std::size_t minSpeciesIdx = 0; minSpeciesIdx < nMin; ++minSpeciesIdx) {
                const auto& single_mineral = mineral[minSpeciesIdx];
                Cmin_[minSpeciesIdx].resize(numGridDof);
                minWt_[minSpeciesIdx].resize(numGridDof);

                // Initial weight fraction for mineral
                setInitialConcentrations_(single_mineral, minWt_[minSpeciesIdx]);
            }
        }

        // Initialize ion exchange species
        const std::size_t nIo = geoChemInterface_->numberOfIonExchange();
        if (nIo > 0) {
            Cio_.resize(nIo);
            for (std::size_t ioIdx = 0; ioIdx < nIo; ++ioIdx) {
                const auto& single_io = ion_exchange[ioIdx];
                Cio_[ioIdx].resize(numGridDof);

                // Initial ion exchange
                setInitialConcentrations_(single_io, Cio_[ioIdx]);
            }
        }
    }

    /*!
    * \brief Calculations before a time integration
    *
    * Updates variables from the previous time step to be used in endTimeStep()
    */
    void beginTimeStep()
    {
        // Return if GEOCHEM is not activated
        if (!eclState_.runspec().geochem().enabled()) {
            return;
        }
        Dune::Timer timer;

        // Store variables from previous time step
        updateStorageCache_();

        // Equilibrate the initial state, which is only done in the first time step
        if (!initialEquilibrationDone_) {
            initialEquilibration_();
        }
        timing_.total += timer.elapsed();
    }

    /*!
    * \brief Calculations after a time integration
    *
    * \note The reactive transport step is done here!
    */
    void endTimeStep()
    {
        if (!eclState_.runspec().geochem().enabled()) {
            return;
        }
        Dune::Timer timer;

        // Reactive transport
        if (transportSolver_ == TransportSolver::Explicit) {
            advanceSpeciesFieldsExplicit_();
        } else {
            advanceSpeciesFieldsImplicit_();
        }

        timing_.total += timer.elapsed();
    }

    /*!
     * \brief Geochemistry section of the timing summary at the end of the simulation
     *
     * \returns The section, or an empty string if GEOCHEM is not activated
     *
     * \note The times are those of rank 0, like the rest of the Flow summary.
     */
    std::string timingSummary() const
    {
        if (!eclState_.runspec().geochem().enabled()) {
            return {};
        }

        const auto& t = timing_;
        const bool isExplicit = transportSolver_ == TransportSolver::Explicit;
        auto average = [](const int total, const int count) {
            return count > 0 ? static_cast<double>(total) / count : 0.0;
        };
        std::string summary = "Geochemistry (part of pre/post step)\n";
        summary += fmt::format("Simulation time:            {:9.2f} s\n", t.total);
        summary += fmt::format("  Transport:                {:9.2f} s\n",
                               t.transportSetup + t.transportUpdate + t.assembly + t.linearSolve);
        summary += fmt::format("    Setup:                    {:7.2f} s\n", t.transportSetup);
        if (isExplicit) {
            summary += fmt::format("    Update:                   {:7.2f} s\n", t.transportUpdate);
        } else {
            summary += fmt::format("    Assembly:                 {:7.2f} s\n", t.assembly);
            summary += fmt::format("    Linear solve:             {:7.2f} s\n", t.linearSolve);
        }
        summary += fmt::format("  Chemistry:                {:9.2f} s\n", t.chemistry);
        if (const auto lookups = geoChemInterface_->splayTreeLookups(); lookups > 0) {
            const auto solves = geoChemInterface_->splayTreeSolves();
            const double skipped = 100.0 * static_cast<double>(lookups - solves) / lookups;
            summary += fmt::format(
                "Splay tree lookups:      {:9} ({:.1f} % of chemistry solves skipped)\n",
                lookups,
                skipped);
        }
        if (isExplicit) {
            summary
                += fmt::format("Explicit substeps:       {:9} (avg {:.1f}, max {} per time step)\n",
                               numSubstepsTotal_,
                               average(numSubstepsTotal_, numTimeSteps_),
                               numSubstepsMax_);
            return summary;
        }
        if (simulator_.gridView().comm().size() > 1) {
            summary
                += fmt::format("Overall rank iterations: {:9} (avg {:.1f}, max {} per time step)\n",
                               numRankIterationsTotal_,
                               average(numRankIterationsTotal_, numTimeSteps_),
                               numRankIterationsMax_);
        }
        if (transportSolver_ == TransportSolver::Reorder) {
            // A component of one cell is not a loop
            const int largestLoop = reorderLargestComponent_ > 1 ? reorderLargestComponent_ : 0;
            summary += fmt::format("Max. reorder flow loops: {:9} (avg {:.1f} per solve)\n",
                                   reorderLoopsMax_,
                                   average(reorderLoopsTotal_, numReorderSolves_));
            summary += fmt::format("Reorder largest loop:    {:9} cells\n", largestLoop);
            summary += fmt::format("Overall GS iterations:   {:9} (avg {:.1f}, max {} per solve)\n",
                                   reorderSweepsTotal_,
                                   average(reorderSweepsTotal_, numReorderSolves_),
                                   reorderSweepsMax_);
            summary += fmt::format("ISTL fallbacks:          {:9}\n", numIstlFallbacks_);
        }
        if (numIstlSolves_ > 0) {
            summary
                += fmt::format("Overall ISTL iterations: {:9} (avg {:.1f}, max {} per species)\n",
                               numIstlIterationsTotal_,
                               average(numIstlIterationsTotal_, numIstlSolves_),
                               numIstlIterationsMax_);
        }
        return summary;
    }

    /*!
    * \brief Get number of species
    *
    * \returns Number of transported species
    */
    std::size_t numSpecies() const
    {
        return speciesNames_.size();
    }

    /*!
    * \brief Get number of minerals
    *
    * \returns Number of minerals
    */
    std::size_t numMinerals() const
    {
        return mineralNames_.size();
    }

    /*!
    * \brief Get number of ion exchange species
    *
    * \returns Number of ion exchange
    */
    std::size_t numIonEx() const
    {
        return ionExNames_.size();
    }

    /*!
    * \brief Get a particular species name
    *
    * \param speciesIdx Index of species
    * \returns String with queried species name
    */
    const std::string& speciesName(unsigned speciesIdx) const
    {
        return speciesNames_[speciesIdx];
    }

    /*!
    * \brief Get (reference to) a particular mineral name
    *
    * \param minSpeciesIdx Index of mineral
    * \returns String with queried mineral name
    */
    const std::string& mineralName(unsigned minSpeciesIdx) const
    {

        return mineralNames_[minSpeciesIdx];
    }

    /*!
    * \brief Get (reference to) a particular ion exchange name
    *
    * \param ionExIdx Index of ion exchange
    * \returns String with queried ion exchage name
    */
    const std::string& ionExchangeName(unsigned ionExIdx) const
    {

        return ionExNames_[ionExIdx];
    }

    /*!
    * \brief Get concentration of a species at a grid cell
    *
    * \param speciesIdx Index of species
    * \param globalDofIdx Cell index
    * \returns Concentration of species
    */
    Scalar speciesConcentration(int speciesIdx, int globalDofIdx) const
    {
        if (concentration_.empty()) {
            return 0.0;
        }

        return concentration_[speciesIdx][globalDofIdx];
    }

    /*!
    * \brief Get concentration of a mineral at a grid cell
    *
    * \param minSpeciesIdx Index of mineral (deck order)
    * \param globalDofIdx Cell index
    * \returns Concentration of mineral
    */
    Scalar mineralConcentration(int minSpeciesIdx, int globalDofIdx) const
    {
        if (Cmin_.empty()) {
            return 0.0;
        }

        // Cmin_ is in solver order, minSpeciesIdx is in deck order
        return Cmin_[deckToSolverMineral_[minSpeciesIdx]][globalDofIdx];
    }

    /*!
    * \brief Get pH in a grid cell
    *
    * \param globalDofIdx Cell index
    * \returns pH
    */
    Scalar PH(int globalDofIdx) const
    {
        if (pH_.empty()) {
            return 0.0;
        }

        return pH_[globalDofIdx];
    }

    /*!
    * \brief Get all "standard" wells' species concentration rates
    *
    * \returns Container with well species concentration rates
    */
    const std::unordered_map<int, std::vector<WellTracerRate<Scalar>>>&
    getWellSpeciesRates() const
    {
        return wellSpeciesRate_;
    }

    /*!
    * \brief Get all multisegmented wells' species concentration rates
    *
    * \returns Container with well species concentration rates
    */
    const std::unordered_map<int, std::vector<MSWellTracerRate<Scalar>>>&
    getMswSpeciesRates() const
    {
        return mSwSpeciesRate_;
    }

    /*!
    * \brief Set species concentration rate in a grid cell
    *
    * \param speciesIdx Index of mineral
    * \param globalDofIdx Cell index
    * \param value Species concentration for grid cell
    */
    void setSpeciesConcentration(int speciesIdx, int globalDofIdx, Scalar value)
    {
        concentration_[speciesIdx][globalDofIdx] = value;
    }

    /*!
    * \brief Serialize variables
    *
    * \param serializer Byte array conversion
    */
    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(concentration_);
        serializer(Cads_);
        serializer(Cmin_);
        serializer(pH_);
        serializer(sigma_);
        serializer(psi_);
        serializer(initialEquilibrationDone_);
        serializer(wellSpeciesRate_);
        serializer(mSwSpeciesRate_);
    }


protected:
    /*!
     * \brief Set initial concentrations for a (single) species
     *
     * \param single_species Species config
     * \param concentration Initial concentration vector to be set
     */
    void setInitialConcentrations_(const GenericSpeciesConfig::SpeciesEntry& single_species,
                                   SpeciesVector& concentration)
    {
        // *BLK
        if (single_species.concentration.has_value()) {
            const auto& species_concentration = single_species.concentration.value();
            if (species_concentration.size() != static_cast<std::size_t>(cartMapper_.cartesianSize())) {
                throw std::runtime_error("Size of S/M/IBLK " + single_species.name + " is wrong!");
            }

            // The *BLK concentrations are given for each Cartesian cell, while the concentration
            // vector has an entry for each active cell
            for (std::size_t globalDofIdx = 0; globalDofIdx < concentration.size();
                 ++globalDofIdx) {
                const int cartDofIdx = cartMapper_.cartesianIndex(globalDofIdx);
                concentration[globalDofIdx] = species_concentration[cartDofIdx];
            }
        }
        // *VDP
        else if (single_species.svdp.has_value()) {
            const auto& species_svdp = single_species.svdp.value();
            const auto& centroids = simulator_.vanguard().cellCentroids();

            // For each each grid cell, evaluate *VDP and assign to concentration vector
            std::for_each(
                concentration.begin(), concentration.end(),
                [idx = 0, &species_svdp, &centroids](auto& conc) mutable
                {
                    conc = species_svdp.evaluate("SPECIES_CONCENTRATION", centroids(idx)[2]);
                    ++idx;
                }
            );
        }
        // Zero initial condition
        else {
            OpmLog::warning(fmt::format("No S/M/IBLK or S/M/IVDP given for species {}. "
                                        "Initial values set to zero. ", single_species.name));
            std::ranges::fill(concentration, 0.0);
        }
    }

    /*!
    * \brief Compute black oil equation volume term
    *
    * \param globalDofIdx Cell index
    * \param timeIdx Time step index
    * \return Black oil volume term
    */
    Scalar computeVolume_(const unsigned globalDofIdx,
                          const unsigned timeIdx) const
    {
        const auto& intQuants = simulator_.model().intensiveQuantities(globalDofIdx, timeIdx);
        const auto& fs = intQuants.fluidState();
        constexpr Scalar min_volume = 1e-10;

        return std::max(decay<Scalar>(fs.saturation(waterPhaseIdx)) *
                        decay<Scalar>(fs.invB(waterPhaseIdx)) *
                        decay<Scalar>(intQuants.porosity()),
                        min_volume);
    }

    /*!
    * \brief Compute black oil equation flux term
    *
    * \param elemCtx Reference to element context object
    * \param scvfIdx (Local) control volume index
    * \param timeIdx Time step index
    * \return Black oil flux term and boolean indicating upstream cell or not
    */
    std::pair<Scalar, bool> computeFlux_(const ElementContext& elemCtx,
                                         const unsigned scvfIdx,
                                         const unsigned timeIdx) const
    {
        const auto& stencil = elemCtx.stencil(timeIdx);
        const auto& scvf = stencil.interiorFace(scvfIdx);

        const auto& extQuants = elemCtx.extensiveQuantities(scvfIdx, timeIdx);
        const unsigned inIdx = extQuants.interiorIndex();

        unsigned upIdx = extQuants.upstreamIndex(waterPhaseIdx);
        const auto& intQuants = elemCtx.intensiveQuantities(upIdx, timeIdx);
        const auto& fs = intQuants.fluidState();
        Scalar v = decay<Scalar>(extQuants.volumeFlux(waterPhaseIdx))
                   * decay<Scalar>(fs.invB(waterPhaseIdx));

        const Scalar A = scvf.area();
        return std::pair{A * v, inIdx == upIdx};
    }

    /*!
    * \brief Update cache for reactive transport step
    *
    * \warning Everything that is need from Flow -and is not stored before endTimeStep()- must be saved here!
    */
    void updateStorageCache_()
    {
        // Update concentration from previous time step
        concentrationInitial_ = concentration_;

        // Parallel loop over element chunks
        #ifdef _OPENMP
        #pragma omp parallel for
        #endif
        for (const auto& chunk : element_chunks_) {
            ElementContext elemCtx(simulator_);

            for (const auto& elem : chunk) {
                elemCtx.updatePrimaryStencil(elem);
                elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);
                const Scalar extrusionFactor = elemCtx.intensiveQuantities(/*dofIdx=*/ 0, /*timeIdx=*/0).extrusionFactor();
                const Scalar scvVolume = elemCtx.stencil(/*timeIdx=*/0).subControlVolume(/*dofIdx=*/ 0).volume() * extrusionFactor;
                const unsigned globalDofIdx = elemCtx.globalSpaceIndex(0, /*timeIdx=*/0);

                vol1_[globalDofIdx] = computeVolume_(globalDofIdx, 0) * scvVolume;
            }
        }
    }

    /*!
     * \brief Send the concentrations in the cells owned by this rank to the ranks that have them as
     *        overlap cells
     *
     * \param concentrations Concentration vector for each species
     */
    void communicateConcentrations_(std::vector<SpeciesVector>& concentrations)
    {
        auto handle = VectorVectorDataHandle<GridView, std::vector<SpeciesVector>>(
            concentrations, simulator_.gridView());
        simulator_.gridView().communicate(
            handle, Dune::InteriorBorder_All_Interface, Dune::ForwardCommunication);
    }

    /*!
    * \brief Equilibrate the geochemical system in all interior cells with the initial concentrations
    *
    * \note Done once, in the first beginTimeStep(), so every cell is equilibrated before any
    * transport is calculated. Uses the concentrations stored by updateStorageCache_().
    */
    void initialEquilibration_()
    {
        Dune::Timer timer;
        ElementContext elemCtx(simulator_);
        for (const auto& elem : elements(simulator_.gridView())) {
            if (elem.partitionType() != Dune::InteriorEntity) {
                continue;
            }

            elemCtx.updateStencil(elem);
            const unsigned I = elemCtx.globalSpaceIndex(/*dofIdx=*/ 0, /*timeIdx=*/0);
            solveChemistry_(/*dt=*/0.0, I, /*initial_equil=*/true);
        }

        // The overlap cells, which are owned by other ranks, must have the equilibrated values too
        communicateConcentrations_(concentrationInitial_);
        timing_.chemistry += timer.elapsed();

        initialEquilibrationDone_ = true;
    }

    /*!
    * \brief Run reactive transport solver and post-processing
    *
    * \note The actual reactive transport solver is in speciesEquationsExplicit_()
    */
    void advanceSpeciesFieldsExplicit_()
    {
        // Calculate new concentration fields for each species
        speciesEquationsExplicit_();
        finalizeSpeciesFields_();
    }

    /*!
     * \brief Post-processing of the species fields after the transport solve
     *
     * Shared by the explicit and the reorder solver.
     */
    void finalizeSpeciesFields_()
    {
        // Post-processing for concentration output
        // Only interior cells are processed, the overlap cells are overwritten by the
        // communication below.
        for (const auto globalDofIdx : interiorDofs_) {
            const auto& intQuants = simulator_.model().intensiveQuantities(globalDofIdx, 0);
            const auto& fs = intQuants.fluidState();
            const Scalar Sw = decay<Scalar>(fs.saturation(waterPhaseIdx));

            for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
                if (concentration_[sIdx][globalDofIdx] < 0.0 || Sw < tolSat) {
                    concentration_[sIdx][globalDofIdx] = 0.0;
                }
            }
        }

        // The overlap cells are not calculated here, they get the values from the rank that owns
        // them. This is needed for the flux terms of the next time step.
        Dune::Timer timer;
        communicateConcentrations_(concentration_);
        timing_.chemistry += timer.elapsed();

        // Correct the reported rates of the producers with cross flow, then convert to raw rates
        correctCrossFlowRates_();
        convertEffectiveRatesToRawRates_();
    }

    /*!
     * \brief Correct the reported species rates of the producers with cross flow
     *
     * If the well rate is larger than the sum of the producing connection rates, some connections
     * inject. The reported rates are then scaled with the ratio of the well rate to the sum of
     * the producing rates, or set to zero if the well rate is below a small threshold.
     */
    void correctCrossFlowRates_()
    {
        const auto& wellPtrs = simulator_.problem().wellModel().localNonshutWells();
        for (const auto& wellPtr : wellPtrs) {
            const auto& eclWell = wellPtr->wellEcl();
            if (!eclWell.isProducer()) {
                continue;
            }

            const std::size_t well_index
                = simulator_.problem().wellModel().wellState().index(eclWell.name()).value();
            const auto& ws = simulator_.problem().wellModel().wellState().well(well_index);

            Scalar rateWellNeg = 0.0;
            for (std::size_t i = 0; i < ws.perf_data.size(); ++i) {
                const auto I = ws.perf_data.cell_index[i];
                const Scalar rate = wellPtr->volumetricSurfaceRateForConnection(I, waterPhaseIdx);
                if (rate < 0.0) {
                    rateWellNeg += rate;
                }
            }

            // TODO: Some inconsistencies here that perhaps should be clarified. The "official" rate
            // is occasionally significantly different from the sum over connections. Only observed
            // for small values, negligible for the rate itself, but matters when used to calculate
            // species concentrations.
            const Scalar rateWellTotal = ws.surface_rates[waterPhaseIdx];

            // The well rate and the connection rates differ by the tolerance of the well solver
            // also without cross flow, so a small relative difference is not cross flow.
            constexpr Scalar crossFlowTolerance = 1.0e-6;
            if (rateWellTotal - rateWellNeg
                > crossFlowTolerance * std::abs(rateWellNeg)) { // Cross flow
                constexpr Scalar bucketPrDay
                    = 10.0 / (1000. * 3600. * 24.); // ... keeps (some) trouble away
                const Scalar factor
                    = (rateWellTotal < -bucketPrDay) ? rateWellTotal / rateWellNeg : 0.0;
                for (auto& speciesRate : wellSpeciesRate_[eclWell.seqIndex()]) {
                    speciesRate.rate *= factor;
                }
            }
        }
    }

    /*!
     * \brief Convert the reported well species rates from effective to raw rates
     *
     * The connection rates from the well model include the well efficiency factor, which is right
     * for the species that are injected and produced in the cells. The reported rates should not
     * include it.
     */
    void convertEffectiveRatesToRawRates_()
    {
        const auto& wellPtrs = simulator_.problem().wellModel().localNonshutWells();
        for (const auto& wellPtr : wellPtrs) {
            const auto& eclWell = wellPtr->wellEcl();
            const auto wellSeqIndex = eclWell.seqIndex();
            const auto invWellEffFactor
                = 1.0 / std::max<Scalar>(1.0e-10, wellPtr->wellEfficiencyFactor());

            std::ranges::for_each(wellSpeciesRate_[wellSeqIndex], [&](WellTracerRate<Scalar>& wsr) {
                wsr.rate *= invWellEffFactor;
            });
            if (eclWell.isMultiSegment()) {
                std::ranges::for_each(
                    mSwSpeciesRate_[wellSeqIndex], [&](MSWellTracerRate<Scalar>& wsr) {
                        std::ranges::for_each(wsr.rate,
                                              [&](auto& item) { item.second *= invWellEffFactor; });
                    });
            }
        }
    }

    /*!
     * \brief Get the transport solver from the name given in the runtime parameter
     *
     * \param name Name of the solver, "explicit", "reorder" or "istl"
     * \returns The transport solver
     */
    static TransportSolver parseTransportSolver_(const std::string& name)
    {
        if (name == "explicit") {
            return TransportSolver::Explicit;
        }
        if (name == "reorder") {
            return TransportSolver::Reorder;
        }
        if (name == "istl") {
            return TransportSolver::Istl;
        }
        throw std::invalid_argument(fmt::format(
            "Unknown geochemistry transport solver '{}', use 'explicit', 'reorder' or 'istl'",
            name));
    }

    /*!
     * \brief Prepare the species equations of a time step
     *
     * Clears the well output, calculates the well terms and the quantities of the interior cells
     * that are constant during the time step.
     *
     * \param elemCtx Reference to element context object
     */
    void prepareSpeciesEquations_(ElementContext& elemCtx)
    {
        // Clear well containers
        wellSpeciesRate_.clear();
        mSwSpeciesRate_.clear();

        // Reserve new space
        const auto& wellPtrs = simulator_.problem().wellModel().localNonshutWells();
        wellSpeciesRate_.reserve(wellPtrs.size());
        mSwSpeciesRate_.reserve(wellPtrs.size());

        // Calculate well terms. The perforations of a rank are only in its interior cells.
        wellSources_.clear();
        producerConnections_.clear();
        for (const auto& wellPtr : wellPtrs) {
            computeWellTerms_(*wellPtr);
        }

        // Quantities that are constant during the time step
        prepareInteriorCells_(elemCtx);
    }

    /*!
     * \brief Reactive transport solver with explicit scheme
     *
     * The time step is split in as many substeps as needed to keep the Courant number below 1, so
     * that no cell loses more water than it holds in a substep. The fluxes and well rates are those
     * of the time step, and the pore volume changes linearly from the old to the new value. Each
     * substep does the transport and then the chemistry, so the chemistry follows the water as it
     * moves through the cells. With a Courant number below 1 there is a single substep.
     */
    void speciesEquationsExplicit_()
    {
        Dune::Timer timer;
        ElementContext elemCtx(simulator_);
        const Scalar dt = elemCtx.simulator().timeStepSize();
        prepareSpeciesEquations_(elemCtx);

        // Transport from the concentrations at the start of the time step
        for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
            concentration_[sIdx] = concentrationInitial_[sIdx];
        }
        const int numSubsteps = numberOfSubsteps_(dt);
        ++numTimeSteps_;
        numSubstepsTotal_ += numSubsteps;
        numSubstepsMax_ = std::max(numSubstepsMax_, numSubsteps);
        timing_.transportSetup += timer.elapsed();

        for (int substep = 0; substep < numSubsteps; ++substep) {
            timer.reset();
            transportSubstepExplicit_(substep, numSubsteps, dt / numSubsteps);
            timing_.transportUpdate += timer.elapsed();

            // Equilibrate geochemical system
            timer.reset();
            const Scalar substepFraction = static_cast<Scalar>(substep + 1) / numSubsteps;
            for (const auto I : interiorDofs_) {
                solveChemistry_(dt / numSubsteps, I, /*initial_equil=*/false, substepFraction);
            }
            communicateConcentrations_(concentration_);
            timing_.chemistry += timer.elapsed();
        }
    }

    /*!
     * \brief Run implicit reactive transport solver and post-processing
     *
     * Alternative to advanceSpeciesFieldsExplicit_(), with the same post-processing.
     *
     * \note The actual reactive transport solver is in speciesEquationsImplicit_()
     */
    void advanceSpeciesFieldsImplicit_()
    {
        speciesEquationsImplicit_();
        finalizeSpeciesFields_();
    }

    /*!
     * \brief Implicit upwind reactive transport
     *
     * For each species, in one time step:
     *
     *     (V + dt * Q_out + dt * Q_prod) C = V0 * C0 + dt * sum_up (Q_in * C_up) + dt * inj
     *
     * with V0 and V the water volumes before and after the time step. With the volume correction,
     * the factor of C is V0 + dt * Q_in + dt * Q_inj. All species share the matrix, which is solved
     * with the reorder solver (cell by cell in the order of the flow) or with ISTL, see
     * solveTransport_(). The chemistry is solved after the transport.
     *
     * Overlap cells are identity rows. The ranks iterate (block Jacobi) until the overlap cells do
     * not change.
     */
    void speciesEquationsImplicit_()
    {
        Dune::Timer timer;
        ElementContext elemCtx(simulator_);
        const Scalar dt = elemCtx.simulator().timeStepSize();
        prepareSpeciesEquations_(elemCtx);
        timing_.transportSetup += timer.elapsed();

        timer.reset();
        if (!transportMatrix_) {
            createTransportMatrix_(elemCtx);
        }

        const std::size_t numDofs = vol1_.size();
        const std::size_t nSpecies = numSpecies();

        // The water that comes in from the overlap cells
        struct OverlapInflow
        {
            std::size_t cell;
            std::size_t overlapCell;
            Scalar flux;
        };

        // The rows of the overlap cells are the identity. The rows of the interior cells get the
        // water that flows in from the other interior cells.
        auto& matrix = *transportMatrix_;
        matrix = 0.0;
        for (std::size_t I = 0; I < numDofs; ++I) {
            if (!isInteriorDof_[I]) {
                matrix[I][I][0][0] = 1.0;
            }
        }

        // The water that flows over the faces of each cell, per time. It is the water that flows
        // out of the cell, or with the volume correction, the water that flows into it.
        const bool volumeCorrection = param_.volume_correction_;
        std::vector<Scalar> faceWater(numDofs, 0.0);
        std::vector<OverlapInflow> overlapInflows;
        for (const auto I : interiorDofs_) {
            for (const auto& face : faceFluxes_[I]) {
                const std::size_t J = face.neighbour;
                if (isInteriorDof_[J]) {
                    // The flux over a face is calculated from both sides. To use the same
                    // flux in both cells, the cell with the lowest index is used
                    if (J > I) {
                        // The row of the cell the water enters gets the cell it comes from
                        if (face.flux > 0.0) {
                            matrix[J][I][0][0] -= dt * face.flux;
                        } else if (face.flux < 0.0) {
                            matrix[I][J][0][0] += dt * face.flux;
                        }
                        // The cell the water leaves, or with the volume correction, the cell it
                        // enters
                        faceWater[(face.flux > 0.0) == volumeCorrection ? J : I]
                            += std::abs(face.flux);
                    }
                } else if (face.flux > 0.0) {
                    if (!volumeCorrection) {
                        faceWater[I] += face.flux;
                    }
                } else if (face.flux < 0.0) {
                    overlapInflows.push_back({I, J, -face.flux});
                    if (volumeCorrection) {
                        faceWater[I] -= face.flux;
                    }
                }
            }
        }

        // Volume terms, wells and storage. Produced water belongs to the factor with the new
        // volume, injected water to the factor of the volume correction.
        std::vector<TransportVector> rhsFixed(nSpecies, TransportVector(numDofs));
        for (auto& rhs : rhsFixed) {
            rhs = 0.0;
        }
        for (const auto I : interiorDofs_) {
            matrix[I][I][0][0] = (volumeCorrection ? vol1_[I] : volumeNew_[I]) + dt * faceWater[I];
            for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                rhsFixed[sIdx][I] = vol1_[I] * concentrationInitial_[sIdx][I];
            }
        }
        for (const auto& [I, source] : wellSources_) {
            if (volumeCorrection) {
                matrix[I][I][0][0] += dt * source.waterInjectionRate;
            } else {
                matrix[I][I][0][0] -= dt * source.waterProductionRate;
            }
            for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                rhsFixed[sIdx][I] += dt * source.speciesInjectionRate[sIdx];
            }
        }

        // The overlap cells that feed the interior cells
        std::vector<std::size_t> feedingCells;
        feedingCells.reserve(overlapInflows.size());
        for (const auto& inflow : overlapInflows) {
            feedingCells.push_back(inflow.overlapCell);
        }
        std::ranges::sort(feedingCells);
        feedingCells.erase(std::ranges::unique(feedingCells).begin(), feedingCells.end());

        timing_.assembly += timer.elapsed();

        // Transport from the concentrations at the start of the time step, which are also the
        // first guess for the overlap cells
        timer.reset();
        for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
            concentration_[sIdx] = concentrationInitial_[sIdx];
        }
        const auto& comm = simulator_.gridView().comm();
        auto rhs = rhsFixed;
        std::vector<TransportVector> solution(nSpecies, TransportVector(numDofs));
        std::optional<UpwindTransportStatistics> statistics;
        int iteration = 0;
        bool converged = false;
        while (!converged && iteration < maxOverlapIterations) {
            ++iteration;
            rhs = rhsFixed;
            for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                for (std::size_t I = 0; I < numDofs; ++I) {
                    if (!isInteriorDof_[I]) {
                        rhs[sIdx][I] = concentration_[sIdx][I];
                    }
                }
            }
            for (const auto& inflow : overlapInflows) {
                for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                    rhs[sIdx][inflow.cell]
                        += dt * inflow.flux * concentration_[sIdx][inflow.overlapCell];
                }
            }

            // The current concentrations are the first guess. Only the interior cells are copied
            // back, so the overlap cells keep their values.
            for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                for (std::size_t I = 0; I < numDofs; ++I) {
                    solution[sIdx][I] = concentration_[sIdx][I];
                }
            }
            statistics = solveTransport_(matrix, rhs, solution);
            for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                for (const auto I : interiorDofs_) {
                    concentration_[sIdx][I] = solution[sIdx][I];
                }
            }

            if (comm.size() == 1) {
                break;
            }

            // All ranks must communicate the same number of times. The iteration stops when no
            // overlap cell that feeds an interior cell changes on any rank.
            std::vector<Scalar> previous;
            previous.reserve(feedingCells.size() * nSpecies);
            for (const auto J : feedingCells) {
                for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                    previous.push_back(concentration_[sIdx][J]);
                }
            }
            communicateConcentrations_(concentration_);
            Scalar maxChange = 0.0;
            Scalar scale = 0.0;
            std::size_t k = 0;
            for (const auto J : feedingCells) {
                for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                    maxChange = std::max(maxChange,
                                         std::abs(concentration_[sIdx][J] - previous[k++]));
                    scale = std::max(scale, std::abs(concentration_[sIdx][J]));
                }
            }
            maxChange = comm.max(maxChange);
            scale = comm.max(scale);
            converged = maxChange <= overlapTolerance * scale;
        }
        timing_.linearSolve += timer.elapsed();
        ++numTimeSteps_;
        numRankIterationsTotal_ += iteration;
        numRankIterationsMax_ = std::max(numRankIterationsMax_, iteration);
        if (comm.size() > 1 && !converged) {
            OpmLog::warning(fmt::format("The geochemistry transport did not converge between the "
                                        "ranks in {} iterations. The concentrations at the rank "
                                        "borders are not exact. Reduce the time step.",
                                        maxOverlapIterations));
        }
        if (statistics) {
            // Each overlap cell is a component of its own, without couplings
            const int numOverlapDofs = static_cast<int>(numDofs - interiorDofs_.size());
            OpmLog::debug(fmt::format("Geochemistry transport: {} cells in {} components, "
                                      "{} flow loops, largest loop {} cells, {} iterations "
                                      "between the ranks",
                                      interiorDofs_.size(),
                                      statistics->numComponents - numOverlapDofs,
                                      statistics->numLoops,
                                      statistics->largestComponent,
                                      iteration));
        } else {
            OpmLog::debug(fmt::format(
                "Geochemistry transport: ISTL solver, {} iterations between the ranks", iteration));
        }

        // Report the species produced by the producers, with the concentration of the cell after
        // the transport
        for (const auto& connection : producerConnections_) {
            auto& speciesRate = wellSpeciesRate_[connection.wellSeqIndex];
            for (std::size_t sIdx = 0; sIdx < nSpecies; ++sIdx) {
                const Scalar delta = connection.rate * concentration_[sIdx][connection.cell];
                speciesRate[sIdx].rate += delta;
                if (connection.segment >= 0) {
                    mSwSpeciesRate_[connection.wellSeqIndex][sIdx].rate[connection.segment]
                        += delta;
                }
            }
        }

        // Equilibrate geochemical system
        timer.reset();
        for (const auto I : interiorDofs_) {
            solveChemistry_(dt, I);
        }
        timing_.chemistry += timer.elapsed();
    }

    /*!
     * \brief Calculate the quantities of the interior cells that are constant during a time step
     *
     * \param elemCtx Reference to element context object
     */
    void prepareInteriorCells_(ElementContext& elemCtx)
    {
        interiorDofs_.clear();
        isInteriorDof_.assign(vol1_.size(), false);
        for (const auto& elem : elements(simulator_.gridView())) {
            if (elem.partitionType() != Dune::InteriorEntity) {
                continue;
            }

            elemCtx.updateStencil(elem);
            const unsigned I = elemCtx.globalSpaceIndex(/*dofIdx=*/0, /*timeIdx=*/0);
            interiorDofs_.push_back(I);
            isInteriorDof_[I] = true;

            // Update block quantities
            elemCtx.updateAllIntensiveQuantities();
            elemCtx.updateAllExtensiveQuantities();

            // Volume at current time step
            const Scalar extrusionFactor
                = elemCtx.intensiveQuantities(/*dofIdx=*/0, /*timeIdx=*/0).extrusionFactor();
            Valgrind::CheckDefined(extrusionFactor);
            assert(isfinite(extrusionFactor));
            assert(extrusionFactor > 0.0);
            const Scalar scvVolume
                = elemCtx.stencil(/*timeIdx=*/0).subControlVolume(/*dofIdx=*/0).volume()
                * extrusionFactor;
            volumeNew_[I] = computeVolume_(I, 0) * scvVolume;

            // Fluxes over the faces to the neighbour cells
            faceFluxes_[I].clear();
            const std::size_t numInteriorFaces = elemCtx.numInteriorFaces(/*timIdx=*/0);
            for (unsigned scvfIdx = 0; scvfIdx < numInteriorFaces; scvfIdx++) {
                const auto& face = elemCtx.stencil(0).interiorFace(scvfIdx);
                const unsigned j = face.exteriorIndex();
                const unsigned J = elemCtx.globalSpaceIndex(/*dofIdx=*/j, /*timIdx=*/0);
                const auto& [flux, isUp] = computeFlux_(elemCtx, scvfIdx, 0);
                faceFluxes_[I].push_back({J, flux, isUp});
            }
        }
    }

    /*!
     * \brief Solve the implicit transport system of all species
     *
     * With the reorder solver, the cells are solved in the order of the flow, see
     * solveReordered(). If that fails on any rank, all ranks use the ISTL solver instead, since
     * it communicates. With the ISTL solver, see solveIstl_().
     *
     * \param matrix Matrix shared by all species
     * \param rhs Right-hand side of each species
     * \param x Solution of each species, with the first guess on entry
     * \returns Statistics of the reorder solver, or nothing if the ISTL solver was used
     */
    std::optional<UpwindTransportStatistics> solveTransport_(const TransportMatrix& matrix,
                                                             std::vector<TransportVector>& rhs,
                                                             std::vector<TransportVector>& x)
    {
        if (transportSolver_ == TransportSolver::Reorder) {
            const std::vector<TransportVector> guess = x;
            std::optional<UpwindTransportStatistics> statistics;
            try {
                statistics = solveReordered(matrix, rhs, x, reorderSettings);
            } catch (const std::runtime_error& e) {
                OpmLog::warning(fmt::format("Geochemistry reorder solver failed: {}", e.what()));
            }
            const auto& comm = simulator_.gridView().comm();
            if (comm.min(static_cast<int>(statistics.has_value())) == 1) {
                ++numReorderSolves_;
                reorderLoopsTotal_ += statistics->numLoops;
                reorderLoopsMax_ = std::max(reorderLoopsMax_, statistics->numLoops);
                reorderLargestComponent_
                    = std::max(reorderLargestComponent_, statistics->largestComponent);
                reorderSweepsTotal_ += statistics->maxIterations;
                reorderSweepsMax_ = std::max(reorderSweepsMax_, statistics->maxIterations);
                return statistics;
            }
            OpmLog::warning("Geochemistry reorder solver failed, using the ISTL solver instead");
            ++numIstlFallbacks_;
            x = guess;
        }
        const IstlResult result = solveIstl_(matrix, rhs, x);
        numIstlSolves_ += static_cast<int>(rhs.size());
        numIstlIterationsTotal_ += result.iterations;
        numIstlIterationsMax_ = std::max(numIstlIterationsMax_, result.maxIterations);
        if (!result.converged) {
            OpmLog::warning("Geochemistry transport: the ISTL solver did not converge");
        }
        return std::nullopt;
    }

    /*!
     * \brief Solve the implicit transport system of all species with BiCGSTAB
     *
     * Preconditioned with ILU0 in serial and overlapping ILU0 in parallel, with a relative tolerance
     * of istlTolerance. The first guess is the concentration on entry.
     *
     * \param matrix Matrix shared by all species
     * \param rhs Right-hand side of each species, overwritten by the solver
     * \param x Solution of each species, with the first guess on entry
     * \returns Whether the solver converged for all species, and its iterations
     */
    IstlResult solveIstl_(const TransportMatrix& matrix,
                          std::vector<TransportVector>& rhs,
                          std::vector<TransportVector>& x) const
    {
        constexpr int verbosity = 0;
        IstlResult istlResult;
        auto addResult = [&istlResult](const Dune::InverseOperatorResult& result) {
            istlResult.converged = istlResult.converged && result.converged;
            istlResult.iterations += result.iterations;
            istlResult.maxIterations = std::max(istlResult.maxIterations, result.iterations);
        };
#if HAVE_MPI
        if (simulator_.gridView().comm().size() > 1) {
            if constexpr (std::is_same_v<Grid, Dune::CpGrid>) {
                PropertyTree prm;
                prm.put("maxiter", istlMaxIterations);
                prm.put("tol", istlTolerance);
                prm.put("verbosity", verbosity);
                prm.put("solver", std::string("bicgstab"));
                prm.put("preconditioner.type", std::string("paroverilu0"));

                using Communication = Dune::OwnerOverlapCopyCommunication<int, int>;
                using Operator = Dune::OverlappingSchwarzOperator<TransportMatrix,
                                                                  TransportVector,
                                                                  TransportVector,
                                                                  Communication>;
                const auto& cellComm = simulator_.vanguard().grid().cellCommunication();
                Operator op(matrix, cellComm);
                auto dummyWeights = []() { return TransportVector(); };
                Dune::FlexibleSolver<Operator> solver(op, cellComm, prm, dummyWeights, 0);
                for (std::size_t q = 0; q < rhs.size(); ++q) {
                    Dune::InverseOperatorResult result;
                    solver.apply(x[q], rhs[q], result);
                    addResult(result);
                }
                return istlResult;
            } else {
                throw std::logic_error("Grid not supported by the parallel geochemistry ISTL "
                                       "solver");
            }
        }
#endif
        using Operator = Dune::MatrixAdapter<TransportMatrix, TransportVector, TransportVector>;
        Operator op(matrix);
        Dune::SeqScalarProduct<TransportVector> scalarProduct;
        Dune::SeqILU<TransportMatrix, TransportVector, TransportVector> preconditioner(
            matrix, 0, 1);
        Dune::BiCGSTABSolver<TransportVector> solver(
            op, scalarProduct, preconditioner, istlTolerance, istlMaxIterations, verbosity);
        for (std::size_t q = 0; q < rhs.size(); ++q) {
            Dune::InverseOperatorResult result;
            solver.apply(x[q], rhs[q], result);
            addResult(result);
        }
        return istlResult;
    }

    /*!
     * \brief Create the matrix of the implicit transport, with the sparsity pattern of the grid
     *
     * Each cell is coupled to itself and to its neighbours, in both directions, since the
     * direction of the flow changes. Only the entries of the upwind neighbours are nonzero, and the
     * reorder solver ignores the others.
     *
     * \param elemCtx Reference to element context object
     */
    void createTransportMatrix_(ElementContext& elemCtx)
    {
        const std::size_t numDofs = vol1_.size();
        std::vector<std::vector<unsigned>> neighbours(numDofs);
        for (const auto& elem : elements(simulator_.gridView())) {
            elemCtx.updateStencil(elem);
            const auto& stencil = elemCtx.stencil(/*timeIdx=*/0);
            for (unsigned primaryDofIdx = 0; primaryDofIdx < stencil.numPrimaryDof();
                 ++primaryDofIdx) {
                const unsigned I = stencil.globalSpaceIndex(primaryDofIdx);
                for (unsigned dofIdx = 0; dofIdx < stencil.numDof(); ++dofIdx) {
                    neighbours[I].push_back(stencil.globalSpaceIndex(dofIdx));
                }
            }
        }

        transportMatrix_
            = std::make_unique<TransportMatrix>(numDofs, numDofs, TransportMatrix::random);
        for (std::size_t I = 0; I < numDofs; ++I) {
            auto& row = neighbours[I];
            row.push_back(static_cast<unsigned>(I));
            std::ranges::sort(row);
            row.erase(std::ranges::unique(row).begin(), row.end());
            transportMatrix_->setrowsize(I, row.size());
        }
        transportMatrix_->endrowsizes();
        for (std::size_t I = 0; I < numDofs; ++I) {
            for (const auto J : neighbours[I]) {
                transportMatrix_->addindex(I, J);
            }
        }
        transportMatrix_->endindices();
    }

    /*!
     * \brief Number of transport substeps needed to keep the Courant number below the target
     *
     * The Courant number of a cell is the water that leaves the cell in the time step (over its
     * faces and through wells) divided by the water the cell holds. The substeps are as few as
     * needed to keep the Courant number of each cell below the target Courant number. All ranks
     * must use the same number, as the overlap cells are communicated in each substep.
     *
     * \param dt Time step
     * \returns Number of substeps
     */
    int numberOfSubsteps_(const Scalar dt) const
    {
        // Water leaving the cell over its faces and through its wells, divided by its water volume
        // and by the target Courant number, so a value of one means that the cell is at the target
        auto courantRatio = [this, dt](const unsigned I, const Scalar wellOutflow) {
            Scalar outflow = wellOutflow;
            for (const auto& face : faceFluxes_[I]) {
                outflow += std::max<Scalar>(face.flux, 0);
            }
            return dt * outflow / (param_.target_cfl_ * std::min(vol1_[I], volumeNew_[I]));
        };

        Scalar maxCourantRatio = 0.0;
        for (const auto I : interiorDofs_) {
            maxCourantRatio = std::max(maxCourantRatio, courantRatio(I, 0));
        }
        for (const auto& [I, source] : wellSources_) {
            maxCourantRatio = std::max(
                maxCourantRatio, courantRatio(I, std::max<Scalar>(-source.waterProductionRate, 0)));
        }

        // All ranks must use the same number of substeps
        maxCourantRatio = simulator_.gridView().comm().max(maxCourantRatio);

        // Compare as Scalar, as converting a value above INT_MAX to int is undefined
        const Scalar neededSubsteps = std::ceil(maxCourantRatio);
        int numSubsteps = 1;
        if (neededSubsteps > static_cast<Scalar>(maxNumSubsteps)) {
            OpmLog::warning(
                fmt::format("The geochemistry transport needs {:.3g} substeps in a time step "
                            "of {} s, but is limited to {}. Concentrations can become "
                            "negative and are then set to zero. Reduce the time step.",
                            neededSubsteps,
                            dt,
                            maxNumSubsteps));
            numSubsteps = maxNumSubsteps;
        } else {
            numSubsteps = std::max(1, static_cast<int>(neededSubsteps));
            if (numSubsteps > 1) {
                OpmLog::debug(
                    fmt::format("Geochemistry transport uses {} substeps in a time step of {} s",
                                numSubsteps,
                                dt));
            }
        }
        return numSubsteps;
    }

    /*!
     * \brief One explicit upwind substep of the transport of the species
     *
     * \param substep Index of the substep
     * \param numSubsteps Number of substeps
     * \param dtSubstep Length of the substep
     */
    void transportSubstepExplicit_(const int substep, const int numSubsteps, const Scalar dtSubstep)
    {
        // Volume and flux terms
        const Scalar fractionStart = static_cast<Scalar>(substep) / numSubsteps;
        const Scalar fractionEnd = static_cast<Scalar>(substep + 1) / numSubsteps;
        for (const auto I : interiorDofs_) {
            // Volumes at start and end of substep (linear fraction of total volume change)
            const Scalar volumeStart = vol1_[I] + fractionStart * (volumeNew_[I] - vol1_[I]);
            const Scalar volumeEnd = vol1_[I] + fractionEnd * (volumeNew_[I] - vol1_[I]);
            for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
                // Amount at the start and the fluxes from the concentrations at the start
                Scalar amount = volumeStart * concentration_[sIdx][I];
                for (const auto& face : faceFluxes_[I]) {
                    const unsigned upstream = face.isUp ? I : face.neighbour;
                    amount -= dtSubstep * face.flux * concentration_[sIdx][upstream];
                }
                concentrationNext_[sIdx][I] = amount / volumeEnd;
            }
        }

        // Injection/production from wells (loop only over well cells)
        for (const auto& [I, source] : wellSources_) {
            const Scalar volumeEnd = vol1_[I] + fractionEnd * (volumeNew_[I] - vol1_[I]);
            for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
                const Scalar rate = source.speciesInjectionRate[sIdx]
                    + source.waterProductionRate * concentration_[sIdx][I];
                concentrationNext_[sIdx][I] += dtSubstep * rate / volumeEnd;
            }
        }

        // Report the species produced by the producers, which is the amount removed above, averaged
        // over the time step. The concentrations are still those at the start of the substep.
        const Scalar substepWeight = 1.0 / numSubsteps;
        for (const auto& connection : producerConnections_) {
            auto& speciesRate = wellSpeciesRate_[connection.wellSeqIndex];
            for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
                const Scalar delta
                    = substepWeight * connection.rate * concentration_[sIdx][connection.cell];
                speciesRate[sIdx].rate += delta;
                if (connection.segment >= 0) {
                    mSwSpeciesRate_[connection.wellSeqIndex][sIdx].rate[connection.segment]
                        += delta;
                }
            }
        }

        // All cells are updated from the concentrations at the start, then the new values are used
        for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
            for (const auto I : interiorDofs_) {
                concentration_[sIdx][I] = concentrationNext_[sIdx][I];
            }
        }
    }

    /*!
    * \brief Get WSPECIES for a particular species
    *
    * \param eclWell Reference to eclWell object
    * \param name Name of species
    * \param summaryState SummaryState object
    * \returns Concentration of injected species
    */
    Scalar currentWSPECIES_(const Well& eclWell, const std::string& name, const SummaryState& summaryState) const
    {
        return eclWell.getSpeciesProperties().getConcentration(WellTracerProperties::Well { eclWell.name() },
                                                               WellTracerProperties::Tracer { name },
                                                               summaryState);
    }

    /*!
     * \brief Get the well source of a cell, which is created if the cell has none yet
     *
     * \param I Cell index
     */
    WellSource& getWellSource_(const unsigned I)
    {
        auto& source = wellSources_[I];
        if (source.speciesInjectionRate.empty()) {
            source.speciesInjectionRate.assign(numSpecies(), 0);
        }
        return source;
    }

    /*!
     * \brief Calculate single well contribution, shared by the transport solvers
     *
     * The rates are per time. They are used in each transport substep.
     *
     * \param well Reference to well object
     */
    template <class Well>
    void computeWellTerms_(const Well& well)
    {
        // Get simulation wells
        const auto& eclWell = well.wellEcl();

        // Reserve space for species output
        auto& speciesRate = wellSpeciesRate_[eclWell.seqIndex()];
        speciesRate.reserve(numSpecies());
        const bool isMsw = eclWell.isMultiSegment();
        auto* mswSpeciesRate = isMsw
            ? &mSwSpeciesRate_[eclWell.seqIndex()]
            : nullptr;
        if (mswSpeciesRate) {
            mswSpeciesRate->reserve(numSpecies());
        }

        // Init. well output to zero
        for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
            speciesRate.emplace_back(speciesName(sIdx), 0.0);
            if (isMsw) {
                auto& wsr = mswSpeciesRate->emplace_back(speciesName(sIdx));
                wsr.rate.reserve(eclWell.getConnections().size());
                for (std::size_t i = 0; i < eclWell.getConnections().size(); ++i) {
                    wsr.rate.emplace(eclWell.getConnections().get(i).segment(), 0.0);
                }
            }
        }

        // Get WSPECIES info
        std::vector<Scalar> wspecies(numSpecies());
        for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
            wspecies[sIdx] = currentWSPECIES_(eclWell, speciesName(sIdx),
                                              simulator_.problem().wellModel().summaryState());
        }

        // Calculate well term
        const auto& ws = simulator_.problem().wellModel().wellState().well(well.name());
        for (std::size_t i = 0; i < ws.perf_data.size(); ++i) {
            // Get perforation rate
            const auto I = ws.perf_data.cell_index[i];
            const Scalar rate = well.volumetricSurfaceRateForConnection(I, waterPhaseIdx);

            // Injection
            if (rate > 0.0) {
                auto& source = getWellSource_(I);
                source.waterInjectionRate += rate;
                for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
                    // Inject WSPECIES concentration
                    const Scalar inj_species_rate = rate * wspecies[sIdx];
                    source.speciesInjectionRate[sIdx] += inj_species_rate;

                    // Store for reporting here because WSPECIES is constant over time step
                    speciesRate[sIdx].rate += inj_species_rate;
                    if (isMsw) {
                        (*mswSpeciesRate)[sIdx].rate[eclWell.getConnections().get(i).segment()] += inj_species_rate;
                    }
                }
            }
            // Production
            // OBS: storing well rates for reporting done in transportSubstepExplicit_()
            else if (rate < 0.0) {
                // The species are produced with the concentration of the cell
                getWellSource_(I).waterProductionRate += rate;
                if (eclWell.isProducer()) {
                    producerConnections_.push_back(
                        {eclWell.seqIndex(),
                         I,
                         rate,
                         isMsw ? eclWell.getConnections().get(i).segment() : -1});
                }

                for (std::size_t sIdx = 0; sIdx < numSpecies(); ++sIdx) {
                    // Ensure reporting of cross-flow
                    const Scalar inj_species_rate = rate * wspecies[sIdx];
                    speciesRate[sIdx].rate += inj_species_rate;
                }
            }
        }
    }

    /*!
    * \brief Run geochemistry equilibrium solver
    *
    * \param dt Time step
    * \param I Cell index
    * \param initial_equil Optional bool indicating if this is an initial equilibrium solve
    * \param substepFraction Optional fraction of the time step at the end of the transport substep
    */
    void solveChemistry_(Scalar dt,
                         unsigned I,
                         bool initial_equil = false,
                         Scalar substepFraction = 1.0)
    {
        // Ensure that dt == 0 for initial equilibration
        const double dt_geochem = initial_equil ? 0.0 : dt;

        // Initialize total and adsorbed concentrations before equilibration
        const auto& intQuants = simulator_.model().intensiveQuantities(I, 0);
        const auto& fs = intQuants.fluidState();
        double swat = decay<double>(fs.saturation(FluidSystem::waterPhaseIdx));

        // Water saturation at the end of the transport substep, from the same linear change of the
        // water volume over the time step as in the transport
        if (!initial_equil) {
            const Scalar volumeSubstep = vol1_[I] + substepFraction * (volumeNew_[I] - vol1_[I]);
            swat *= volumeSubstep / volumeNew_[I];
        }

        // Minimum water saturation in the initial equilibrium, so that the surface loading does not
        // depend on small saturations. The minerals change only with the water in the cell.
        const double swatMineral = swat;
        if (initial_equil) {
            swat = std::max<double>(swat, minSatInitial);
        }
        std::vector<double> Ctot;
        std::vector<double> Cads;
        const auto nAqu = geoChemInterface_->numberOfAqueousBasisSpecies();
        const auto nBasis = geoChemInterface_->numberOfBasisSpecies();
        Ctot.resize(nBasis, 0.0);
        Cads.resize(nBasis, 0.0);
        for (std::size_t k = 0; k < nAqu; ++k) {
            // Scale with water saturation, similar to ion exchangers
            if (!initial_equil) {
                Cads[k] = Cads_[k][I] / swat;
            }
            Ctot[k] = initial_equil ?
                concentrationInitial_[k][I] : concentration_[k][I];
            Ctot[k] += Cads[k];
        }

        // Setup mineral concentrations before equilibration
        // NOTE: assert checks that number of internal minerals are same as in the OPM deck
        const std::size_t nMin = geoChemInterface_->numberOfMinerals();
        assert(nMin == numMinerals());

        double* log_Amin_ptr = nullptr;
        double* Cmin_ptr = nullptr;
        std::vector<double> Cmin;
        const auto poro = decay<double>(intQuants.porosity());
        if (nMin > 0) {
            // Initial equilibrium solve requires calculation of initial mineral concentration
            if (initial_equil) {
                std::unordered_map<std::string, double> wt_frac;
                wt_frac.reserve(nMin);
                for (std::size_t l = 0; l < nMin; ++l) {
                    wt_frac.emplace(mineralNames_[l], minWt_[l][I]);
                }
                geoChemInterface_->calculate_initial_mineral_concentration(Cmin, poro, wt_frac);
                for (std::size_t l = 0; l < nMin; ++l) {
                    Cmin_[l][I] = Cmin[l];
                }
            }
            else {
                Cmin.resize(nMin);
                for (std::size_t l = 0; l < nMin; ++l) {
                    Cmin[l] = Cmin_[l][I];
                }
            }
            Cmin_ptr = Cmin.data();
            log_Amin_ptr = geoChemInterface_->get_log_a_mineral().data();
        }

        // No need for equilibrium solve in dry cells
        if (swat < tolSat) {
            return;
        }

        // Fluid properties
        const auto temp = decay<double>(fs.temperature(0));
        const auto pres = decay<double>(fs.pressure(waterPhaseIdx));

        // Oil and gas saturations
        double soil = 0.0;
        double sgas = 0.0;
        if (FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)) {
            soil = decay<double>(fs.saturation(FluidSystem::oilPhaseIdx));
        }
        if (FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx)) {
            sgas = decay<double>(fs.saturation(FluidSystem::gasPhaseIdx));
        }
        std::array<double, 3> mass_phase = { swat, soil, sgas };

        // Surface area
        double SA = geoChemInterface_->GetSurfaceArea();

        // Diffusion layer
        // OBS: calculated in set_surface_concentrations()!
        double frac_DL = 0.0;

        // Set surface concentration
        // NOTE: assert checks that number of internal ion exchange species are same as in the OPM deck
        const auto nIon = geoChemInterface_->numberOfIonExchange();
        assert(nIon == numIonEx());

        // Set concentrations for ion exchangers, surface complexes, and diffusive layers in Ctot
        std::unordered_map<std::string, double> Cion;
        if (nIon > 0) {
            Cion.reserve(nIon);
            for (std::size_t m = 0; m < nIon; ++m) {
                Cion.emplace(ionExNames_[m], Cio_[m][I]);
            }
        }
        geoChemInterface_->set_surface_concentrations(mass_phase[0], Ctot, frac_DL, Cion);

        // misc variables
        double pH = pH_[I];
        double sigma = sigma_[I];
        double psi = psi_[I];

        // Run equilibrium solver
        geoChemInterface_->SolveChem_I(Ctot.data(),
                                       Cads.data(),
                                       Cmin_ptr,
                                       log_Amin_ptr,
                                       temp,
                                       pres,
                                       poro,
                                       dt_geochem,
                                       SA,
                                       frac_DL,
                                       mass_phase,
                                       pH,
                                       sigma,
                                       psi);

        // Update mineral concentrations. The change is per water volume and Cmin_ is per pore
        // volume, so scale with water saturation
        if (nMin > 0) {
            for (std::size_t l = 0; l < nMin; ++l) {
                Cmin_[l][I] += Cmin[l] * swatMineral;
            }
        }

        // Update misc variables
        pH_[I] = pH;
        sigma_[I] = sigma;
        psi_[I] = psi;

        // Update species concentrations
        for (std::size_t k = 0; k < nAqu; ++k) {
            Ctot[k] -= Cads[k];
            Cads_[k][I] = Cads[k] * swat;

            if (initial_equil) {
                concentrationInitial_[k][I] = Ctot[k];
            }
            else {
                concentration_[k][I] = Ctot[k];
            }
        }
    }

private:
    std::vector<SpeciesVector> concentrationInitial_;
    std::vector<SpeciesVector> concentration_;
    std::vector<SpeciesVector> Cads_;
    std::vector<SpeciesVector> Cio_;
    std::vector<SpeciesVector> Cmin_;
    std::vector<SpeciesVector> minWt_;
    std::vector<double> pH_;
    std::vector<double> sigma_;
    std::vector<double> psi_;
    std::vector<Scalar> vol1_;
    bool initialEquilibrationDone_{false};

    std::vector<unsigned> interiorDofs_;
    std::vector<bool> isInteriorDof_; //!< Per cell, true for the interior cells of this rank
    std::vector<std::vector<FaceFlux>> faceFluxes_;
    std::vector<Scalar> volumeNew_;
    std::unordered_map<unsigned, WellSource> wellSources_;
    std::vector<ProducerConnection> producerConnections_;
    std::vector<SpeciesVector> concentrationNext_;
    std::unique_ptr<TransportMatrix> transportMatrix_; //!< Matrix of the implicit transport
    std::vector<std::string> speciesNames_;
    std::vector<std::string> mineralNames_;
    std::vector<std::size_t> deckToSolverMineral_;
    std::vector<std::string> ionExNames_;

    std::shared_ptr<OpmGeoChemInterface> geoChemInterface_;

    std::unordered_map<int, std::vector<WellTracerRate<Scalar>>> wellSpeciesRate_;
    std::unordered_map<int, std::vector<MSWellTracerRate<Scalar>>> mSwSpeciesRate_;

    Timing timing_;
    int numTimeSteps_ = 0;
    int numSubstepsTotal_ = 0;
    int numSubstepsMax_ = 0;
    int numRankIterationsTotal_ = 0;
    int numRankIterationsMax_ = 0;
    int numReorderSolves_ = 0;
    int reorderLoopsTotal_ = 0;
    int reorderLoopsMax_ = 0;
    int reorderLargestComponent_ = 0;
    int reorderSweepsTotal_ = 0;
    int reorderSweepsMax_ = 0;
    int numIstlFallbacks_ = 0;
    int numIstlSolves_ = 0;
    int numIstlIterationsTotal_ = 0;
    int numIstlIterationsMax_ = 0;

    Simulator& simulator_;
    const EclipseState& eclState_;
    const CartesianIndexMapper& cartMapper_;
    ElementChunks<GridView, Dune::Partitions::All> element_chunks_;
    GeochemistryModelParameters<Scalar> param_;
    TransportSolver transportSolver_;
};  // class GeochemistryModel
} // namespace Opm

#endif