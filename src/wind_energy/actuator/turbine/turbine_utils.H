#ifndef TURBINE_UTILS_H
#define TURBINE_UTILS_H

#include "src/wind_energy/actuator/turbine/turbine_types.H"
#include "src/wind_energy/actuator/ActParser.H"

namespace kynema_sgf::actuator::utils {
/** Read the inputs common to all turbine actuators
 *
 *  \param disk_source True if the turbine is projected with the ActSrcDisk
 *  source (ADM). Selects the defaults of the disk projection corrections,
 *  see read_disk_projection_corrections.
 */
void read_inputs(
    TurbineBaseData& tdata,
    TurbineInfo& info,
    const utils::ActParser& pp,
    bool disk_source);

/** Set and read the ADM disk projection force corrections
 *
 *  Both TurbineBaseData::tangential_correction and
 *  TurbineBaseData::radial_correction default to \p disk_source (on for disk
 *  turbines, off for line turbines, which do not use them). The input file
 *  can override either with ``tangential_correction`` and
 *  ``radial_correction``.
 */
void read_disk_projection_corrections(
    TurbineBaseData& tdata, const utils::ActParser& pp, bool disk_source);

void prepare_netcdf_file(
    const std::string& /*ncfile*/,
    const TurbineBaseData& /*meta*/,
    const TurbineInfo& /*info*/,
    const ActGrid& /*grid*/);

void write_netcdf(
    const std::string& /*ncfile*/,
    const TurbineBaseData& /*meta*/,
    const TurbineInfo& /*info*/,
    const ActGrid& /*grid*/,
    amrex::Real /*time*/);

} // namespace kynema_sgf::actuator::utils

#endif /* TURBINE_UTILS_H */
