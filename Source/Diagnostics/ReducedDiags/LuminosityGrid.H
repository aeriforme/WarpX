/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * Authors: Arianna Formenti
 * License: BSD-3-Clause-LBNL
 */

#ifndef WARPX_DIAGNOSTICS_REDUCEDDIAGS_LUMINOSITYGRID_H_
#define WARPX_DIAGNOSTICS_REDUCEDDIAGS_LUMINOSITYGRID_H_

#include "Particles/WarpXParticleContainer.H"

#include <AMReX_Box.H>
#include <AMReX_DenseBins.H>
#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_REAL.H>
#include <AMReX_RealVect.H>
#include <AMReX_Vector.H>

#include <string>

/**
 * \brief Grid on which the luminosity diagnostics pair macroparticles.
 *
 * By default, macroparticles are paired in the PIC cells. The parameters
 * `<rd_name>.luminosity_grid.ref_ratio_vect` and `fine_tag_lo/hi` refine these cells,
 * for the diagnostic only, in a rectangular region (default: whole domain).
 */
class LuminosityGrid
{
public:

    using ParticleTileType = WarpXParticleContainer::ParticleTileType;
    using ParticleBins = amrex::DenseBins<ParticleTileType::ParticleTileDataType>;

    /** Part of a tile in which macroparticles are paired in cells of the same size */
    struct PairingRegion
    {
        amrex::Box bin_box;      ///< pairing cells, in the index space refined by `ratio`
        amrex::IntVect ratio = amrex::IntVect::TheUnitVector(); ///< refinement of `bin_box`
        amrex::Box exclude_box;  ///< PIC cells whose macroparticles are paired in another region
        amrex::Real dV = 0;      ///< volume of a pairing cell
        bool pic_cells = false;  ///< whether the region is the whole tile with the PIC cells

        [[nodiscard]] int numCells () const { return static_cast<int>(bin_box.numPts()); }
    };

    explicit LuminosityGrid (std::string const& rd_name);

    /** Split a tile into the refined cells inside the refined region (in chunks of
     *  at most m_max_cells_per_chunk cells) and the PIC cells outside it */
    [[nodiscard]] amrex::Vector<PairingRegion>
    GetPairingRegions (amrex::Geometry const& geom, amrex::Box const& tilebox) const;

    /** Sort the macroparticles of a tile into the cells of a region. Unless the region
     *  has the PIC cells, the bins have one more entry, for macroparticles not paired here. */
    static ParticleBins
    FindParticlesInEachPairingCell (amrex::Geometry const& geom, amrex::MFIter const& mfi,
                                    PairingRegion const& region, ParticleTileType& ptile);

private:
    amrex::IntVect m_ref_ratio = amrex::IntVect::TheUnitVector();
    bool m_has_tag_region = false;
    amrex::RealVect m_fine_tag_lo;
    amrex::RealVect m_fine_tag_hi;
    /// bounds the memory and keeps the number of bins within the int index of amrex::DenseBins
    static constexpr int m_max_cells_per_chunk = 1 << 24;
};

#endif  // WARPX_DIAGNOSTICS_REDUCEDDIAGS_LUMINOSITYGRID_H_
