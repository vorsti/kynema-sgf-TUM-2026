#ifndef TURBINEEXTERNAL_H
#define TURBINEEXTERNAL_H

#include "src/wind_energy/actuator/turbine/turbine_types.H"
#include "src/wind_energy/actuator/turbine/external/ExtTurbIface.H"
#include "src/core/ExtSolver.H"
#include "AMReX_REAL.H"

#include <vector>

using namespace amrex::literals;

namespace kynema_sgf::actuator {

template <typename SolverTurbine, typename SolverData>
struct TurbineExternalData : public TurbineBaseData
{
    amrex::Real density{1.0_rt};
    int velocity_points_offset;

    SolverTurbine ext_data;
    ::ext_turb::ExtTurbIface<SolverTurbine, SolverData>* ext_ptr{nullptr};

    MPI_Comm tcomm{MPI_COMM_NULL};

    //! Set on restart: the external solver's fluid velocity buffer (u, v, w)
    //! at the checkpoint. The FLLC builds its relative velocity from this
    //! buffer, which holds the previous step's velocities; the first FLLC
    //! update after a restart uses the checkpointed values. Cleared after it.
    std::vector<float> restart_fluid_vel;
};

template <typename SolverTurbine, typename SolverData>
struct TurbineFromExtSolver : public TurbineType
{
    using InfoType = TurbineInfo;
    using GridType = ActGrid;
    using MetaType = TurbineExternalData<SolverTurbine, SolverData>;
    using DataType =
        ActDataHolder<TurbineFromExtSolver<SolverTurbine, SolverData>>;

    static std::string identifier()
    {
        return ext_turb::ext_id<SolverTurbine>();
    }
};

} // namespace kynema_sgf::actuator

#endif /* TURBINEEXTERNAL_H */
