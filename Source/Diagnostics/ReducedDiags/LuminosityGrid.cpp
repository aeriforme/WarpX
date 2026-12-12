/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * Authors: Arianna Formenti
 * License: BSD-3-Clause-LBNL
 */
#include "LuminosityGrid.H"

#include "Utils/ParticleUtils.H"
#include "Utils/Parser/ParserUtils.H"
#include "Utils/TextMsg.H"

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Vector.H>

#include <algorithm>
#include <cmath>
#include <vector>

LuminosityGrid::LuminosityGrid (std::string const& rd_name)
{
    const amrex::ParmParse pp(rd_name + ".luminosity_grid");

    amrex::Vector<int> ratio;
    if (utils::parser::queryArrWithParser(pp, "ref_ratio_vect", ratio)) {
        WARPX_ALWAYS_ASSERT_WITH_MESSAGE(
            ratio.size() == AMREX_SPACEDIM && *std::min_element(ratio.begin(), ratio.end()) >= 1,
            rd_name + ".luminosity_grid.ref_ratio_vect needs one integer >= 1 per dimension");
        m_ref_ratio = amrex::IntVect(ratio);
    }

    std::vector<amrex::Real> lo;
    std::vector<amrex::Real> hi;
    m_has_tag_region = utils::parser::queryArrWithParser(pp, "fine_tag_lo", lo);
    const bool hi_specified = utils::parser::queryArrWithParser(pp, "fine_tag_hi", hi);
    WARPX_ALWAYS_ASSERT_WITH_MESSAGE(
        hi_specified == m_has_tag_region && lo.size() == hi.size() &&
        (!m_has_tag_region || lo.size() == AMREX_SPACEDIM),
        rd_name + ".luminosity_grid.fine_tag_lo/hi need one value per dimension each");
    if (m_has_tag_region) {
        m_fine_tag_lo = amrex::RealVect(lo);
        m_fine_tag_hi = amrex::RealVect(hi);
    }
}

amrex::Vector<LuminosityGrid::PairingRegion>
LuminosityGrid::GetPairingRegions (amrex::Geometry const& geom, amrex::Box const& tilebox) const
{
    amrex::Real const dV = AMREX_D_TERM(geom.CellSize(0), *geom.CellSize(1), *geom.CellSize(2));

    // PIC cells of the tile that are refined: as for warpx.fine_tag_lo/hi,
    // those whose center is strictly between fine_tag_lo and fine_tag_hi
    amrex::Box refined = tilebox;
    if (m_has_tag_region) {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            double const a = (m_fine_tag_lo[idim] - geom.ProbLo(idim)) / geom.CellSize(idim) - 0.5;
            double const b = (m_fine_tag_hi[idim] - geom.ProbLo(idim)) / geom.CellSize(idim) - 0.5;
            // clamp before converting to int, the region may extend far beyond the tile
            double const tlo = tilebox.smallEnd(idim) - 1;
            double const thi = tilebox.bigEnd(idim) + 1;
            refined.setSmall(idim, static_cast<int>(std::floor(std::clamp(a, tlo, thi))) + 1);
            refined.setBig(idim, static_cast<int>(std::ceil(std::clamp(b, tlo, thi))) - 1);
        }
    }
    if (m_ref_ratio == amrex::IntVect::TheUnitVector() || !refined.ok()) {
        return {PairingRegion{tilebox, amrex::IntVect::TheUnitVector(), amrex::Box(), dV, true}};
    }

    amrex::Vector<PairingRegion> regions;
    if (refined != tilebox) {
        regions.push_back({tilebox, amrex::IntVect::TheUnitVector(), refined, dV, false});
    }
    // refined cells, halved along the longest side until each chunk is small enough
    amrex::Real const dV_refined = dV / (AMREX_D_TERM(m_ref_ratio[0], *m_ref_ratio[1], *m_ref_ratio[2]));
    amrex::Vector<amrex::Box> to_split{amrex::refine(refined, m_ref_ratio)};
    while (!to_split.empty()) {
        amrex::Box chunk = to_split.back();
        to_split.pop_back();
        if (chunk.numPts() > m_max_cells_per_chunk) {
            int dir = 0;
            int const length = chunk.longside(dir);
            to_split.push_back(chunk.chop(dir, chunk.smallEnd(dir) + length/2));
            to_split.push_back(chunk);
        } else {
            regions.push_back({chunk, m_ref_ratio, amrex::Box(), dV_refined, false});
        }
    }
    return regions;
}

LuminosityGrid::ParticleBins
LuminosityGrid::FindParticlesInEachPairingCell (amrex::Geometry const& geom, amrex::MFIter const& mfi,
                                                PairingRegion const& region, ParticleTileType& ptile)
{
    if (region.pic_cells) {
        return ParticleUtils::findParticlesInEachCell(geom, mfi, ptile);
    }

    amrex::Box const tilebox = mfi.tilebox(amrex::IntVect::TheZeroVector());
    amrex::IntVect const tile_lo = tilebox.smallEnd();
    amrex::IntVect const tile_hi = tilebox.bigEnd();
    amrex::Box const bin_box = region.bin_box;
    amrex::Box const exclude_box = region.exclude_box;
    amrex::IntVect const ratio = region.ratio;
    int const n_cells = region.numCells();
    auto const plo = geom.ProbLoArray();
    auto const dxi = geom.InvCellSizeArray();

    ParticleBins bins;
    bins.build(ptile.numParticles(), ptile.getParticleTileData(), n_cells+1,
        [=] AMREX_GPU_DEVICE (WarpXParticleContainer::ParticleType const & p) noexcept -> int
        {
            amrex::IntVect iv_pic, iv_pair;
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                amrex::Real const x = (p.pos(idim) - plo[idim]) * dxi[idim];
                // PIC cell, kept in the tile as in ParticleUtils::findParticlesInEachCell
                iv_pic[idim] = amrex::Clamp(static_cast<int>(amrex::Math::floor(x)), tile_lo[idim], tile_hi[idim]);
                int const i_sub = static_cast<int>(amrex::Math::floor((x - iv_pic[idim])*ratio[idim]));
                iv_pair[idim] = iv_pic[idim]*ratio[idim] + amrex::Clamp(i_sub, 0, ratio[idim]-1);
            }
            if (exclude_box.contains(iv_pic) || !bin_box.contains(iv_pair)) { return n_cells; }
            return static_cast<int>(bin_box.index(iv_pair));
        });
    return bins;
}
