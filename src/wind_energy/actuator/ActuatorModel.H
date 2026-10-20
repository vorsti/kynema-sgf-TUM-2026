#ifndef ACTUATORMODEL_H
#define ACTUATORMODEL_H

#include "src/core/Factory.H"
#include "src/wind_energy/actuator/actuator_types.H"
#include "src/wind_energy/actuator/actuator_ops.H"
#include "src/wind_energy/actuator/ActSrcLineOp.H"
#include "src/wind_energy/actuator/turbine/ActSrcDiskOp_Turbine.H"
#include "src/wind_energy/actuator/disk/ActSrcDiskOp.H"
#include "src/wind_energy/actuator/ActParser.H"
#include "src/wind_energy/actuator/FLLC.H"

#include <concepts>
#include <cstdlib>
#include <fstream>
#include <vector>

namespace kynema_sgf {

class CFDSim;

namespace actuator {

/** Abstract representation of an actuator source in the flow field.
 *
 *  \ingroup actuator
 *
 *  This class is intended to represent a single object (e.g., turbine, fixed
 *  wing) that exists in the computational domain. A collection of source
 *  objects (e.g., turbines in a wind farm) is modeled using the
 *  kynema_sgf::Actuator physics class that holds a collection of instances of
 *  ActuatorModel and acts on them.
 */
class ActuatorModel
    : public Factory<ActuatorModel, CFDSim&, const std::string&, const int>
{
public:
    static std::string base_identifier() { return "ActuatorModel"; }

    ~ActuatorModel() override = default;

    [[nodiscard]] virtual const std::string& label() const = 0;

    [[nodiscard]] virtual int id() const = 0;

    [[nodiscard]] virtual const ActInfo& info() const = 0;

    virtual ActInfo& info() = 0;

    virtual void read_inputs(const utils::ActParser&) = 0;

    virtual void determine_influenced_procs() = 0;

    virtual void determine_root_proc(amrex::Vector<int>&) = 0;

    virtual void init_actuator_source() = 0;

    [[nodiscard]] virtual int num_velocity_points() const = 0;

    virtual void update_positions(VecSlice&) = 0;

    virtual void update_fields(const VecSlice&, const RealSlice&) = 0;

    virtual void compute_forces() = 0;

    virtual void compute_source_term(
        int lev, const amrex::MFIter& mfi, const amrex::Geometry& geom) = 0;

    virtual void prepare_outputs(const std::string&) = 0;

    virtual void write_outputs() = 0;

    //! Write actuator state needed for an exact restart into a checkpoint
    virtual void write_checkpoint(const std::string& /*chkdir*/) {}

    //! Read actuator state written by write_checkpoint on restart
    virtual void read_checkpoint(const std::string& /*chkdir*/) {}
};

/** Concrete implementation of the ActuatorModel for different actuator types.
 *
 *  \ingroup actuator
 *
 *  \tparam ActTrait An actuator type trait that defines the behavior of the
 *  different actions (initialization, velocity sampling, force computation, and
 *  momentum source term computations) that are executed by the ActuatorModel
 *  class through the kynema_sgf::Actuator physics driver class.
 *
 *  \tparam SrcTrait A source type trait that defines how the forcing term is
 *  computed, e.g., if the turbine rotor is represented as a line or a disk. For
 *  most cases, like the fixed wing case, this will just be line, therefore, it
 *  is set as default for convenience.
 */
template <typename ActTrait, typename SrcTrait = ActSrcLine>
class ActModel : public ActuatorModel::Register<ActModel<ActTrait, SrcTrait>>
{
private:
    //! Instance that holds all data related to a particular actuator type
    typename ActTrait::DataType m_data;

    //! Source computation operator
    ops::ActSrcOp<ActTrait, SrcTrait> m_src_op;

    //! Outputs processor
    ops::ProcessOutputsOp<ActTrait, SrcTrait> m_out_op;

public:
    static std::string identifier()
    {
        return ActTrait::identifier() + SrcTrait::identifier();
    }

    /**
     *  \param sim CFD simulation environment instance
     *  \param label Unique string identifier for this instance
     *  \param id Unique integer tag for this instance
     */
    ActModel(CFDSim& sim, const std::string& label, const int id)
        : m_data(sim, label, id), m_src_op(m_data), m_out_op(m_data)
    {}

    //! Return the unique identifier (name) for this instance
    [[nodiscard]] const std::string& label() const override
    {
        return m_data.info().label;
    }

    //! Return the unique tag (integer ID) for this instance
    [[nodiscard]] int id() const override { return m_data.info().id; }

    //! Return the core info object for this actuator instance
    [[nodiscard]] const ActInfo& info() const override { return m_data.info(); }

    //! Return the core info object for this actuator instance
    ActInfo& info() override { return m_data.info(); }

    //! Return the meta info object for this actuator instance
    [[nodiscard]] const auto& meta() const { return m_data.meta(); }

    //! Return the actuator grid for inspection and diagnostics
    [[nodiscard]] const auto& grid() const { return m_data.grid(); }

    void read_inputs(const utils::ActParser& pp) override
    {
        ops::ReadInputsOp<ActTrait, SrcTrait>()(m_data, pp);
        m_out_op.read_io_options(pp);
    }

    void determine_influenced_procs() override
    {
        ops::determine_influenced_procs<ActTrait>(m_data);
    }

    void determine_root_proc(amrex::Vector<int>& act_proc_count) override;

    [[nodiscard]] int num_velocity_points() const override;

    void update_positions(VecSlice& pos) override
    {
        ops::UpdatePosOp<ActTrait, SrcTrait>()(m_data);
        const auto& vpos = m_data.grid().vel_pos;
        std::copy(vpos.begin(), vpos.end(), pos.begin());
    }

    void update_fields(const VecSlice& vel, const RealSlice& density) override
    {
        std::copy(vel.begin(), vel.end(), m_data.grid().vel.begin());
        std::copy(
            density.begin(), density.end(), m_data.grid().density.begin());
        ops::UpdateVelOp<ActTrait, SrcTrait>()(m_data);
    }

    void compute_forces() override
    {
        ops::ComputeForceOp<ActTrait, SrcTrait>()(m_data);
        m_src_op.setup_op();
    }

    void compute_source_term(
        const int lev,
        const amrex::MFIter& mfi,
        const amrex::Geometry& geom) override
    {
        m_src_op(lev, mfi, geom);
    }

    void prepare_outputs(const std::string& out_dir) override
    {
        m_out_op.prepare_outputs(out_dir);
    }

    void write_outputs() override { m_out_op.write_outputs(); }

    void init_actuator_source() override
    {
        ops::InitDataOp<ActTrait, SrcTrait>()(m_data);
        m_src_op.initialize();
    }

    //! Per-blade FLLC state of turbines (FLLC relaxation carries memory) and
    //! the external turbine solver (OpenFAST) state
    void write_checkpoint(const std::string& chkdir) override
    {
        if constexpr (has_external_solver()) {
            // The external solver writes its own checkpoint every
            // chkpt_interval CFD steps while advancing. A checkpoint written
            // at any other step (e.g. the final one of a time.max_wall_time
            // stop) needs a matching external checkpoint to restart from.
            auto& meta = m_data.meta();
            auto& tf = meta.ext_data;
            const bool written_while_advancing =
                (tf.chkpt_interval > 0) && (tf.num_substeps > 0) &&
                ((tf.time_index / tf.num_substeps) % tf.chkpt_interval == 0);
            if (m_data.info().is_root_proc && !tf.is_solution0 &&
                !written_while_advancing) {
                meta.ext_ptr->write_turbine_checkpoint(tf.tid_local);
            }
            // Fluid velocity buffer (previous step), needed by the FLLC
            if (m_data.info().is_root_proc && !tf.is_solution0) {
                const int n = tf.length_fluid_velocity(0);
                std::ofstream os(ext_velocity_checkpoint_file(chkdir));
                os << std::hexfloat << "EXT_FLUID_VELOCITY_V1 " << n << '\n';
                for (int dir = 0; dir < 3; ++dir) {
                    const auto* v = tf.fluid_velocity(dir);
                    for (int i = 0; i < n; ++i) {
                        os << static_cast<double>(v[i]) << '\n';
                    }
                }
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                    os.good(),
                    "ActModel: failed to write fluid velocity checkpoint for " +
                        label());
            }
        }
        if constexpr (has_blade_fllc()) {
            const auto& meta = m_data.meta();
            if (meta.fllc.empty() || !m_data.info().is_root_proc) {
                return;
            }
            std::ofstream os(fllc_checkpoint_file(chkdir));
            for (int ib = 0; ib < static_cast<int>(meta.fllc.size()); ++ib) {
                fllc_write_checkpoint(os, meta.fllc[ib], &meta.blades[ib]);
            }
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                os.good(), "ActModel: failed to write FLLC checkpoint for " +
                               label());
        }
    }

    void read_checkpoint(const std::string& chkdir) override
    {
        if constexpr (has_external_solver()) {
            auto& meta = m_data.meta();
            meta.restart_fluid_vel.clear();
            std::ifstream is(ext_velocity_checkpoint_file(chkdir));
            std::string tag;
            int n = 0;
            if (is >> tag >> n && tag == "EXT_FLUID_VELOCITY_V1" && n > 0) {
                meta.restart_fluid_vel.resize(3 * static_cast<size_t>(n));
                for (auto& v : meta.restart_fluid_vel) {
                    std::string tok;
                    is >> tok;
                    v = static_cast<float>(std::strtod(tok.c_str(), nullptr));
                }
                if (!is) {
                    meta.restart_fluid_vel.clear();
                }
            }
        }
        if constexpr (has_blade_fllc()) {
            auto& meta = m_data.meta();
            if (meta.fllc.empty()) {
                return;
            }
            const auto fname = fllc_checkpoint_file(chkdir);
            std::ifstream is(fname);
            if (!is.good()) {
                amrex::Print()
                    << "WARNING: ActModel: no FLLC checkpoint " << fname
                    << " found; FLLC for " << label()
                    << " restarts from a zero correction" << std::endl;
                return;
            }
            AMREX_ALWAYS_ASSERT(meta.fllc.size() == meta.blades.size());
            for (size_t ib = 0; ib < meta.fllc.size(); ++ib) {
                fllc_read_checkpoint(is, meta.fllc[ib], meta.blades[ib]);
            }
            amrex::Print() << "Restored FLLC state for " << label()
                           << " from " << fname << std::endl;
        }
    }

private:
    static constexpr bool has_blade_fllc()
    {
        return requires(typename ActTrait::MetaType & m) {
            { m.fllc } -> std::same_as<std::vector<FLLCData>&>;
            m.blades;
        };
    }

    static constexpr bool has_external_solver()
    {
        return requires(typename ActTrait::MetaType & m) {
            m.ext_data.time_index;
            m.ext_data.tid_local;
            m.ext_ptr->write_turbine_checkpoint(m.ext_data.tid_local);
            m.restart_fluid_vel;
        };
    }

    std::string ext_velocity_checkpoint_file(const std::string& chkdir) const
    {
        return chkdir + "/ext_fluid_vel_" + label();
    }

    std::string fllc_checkpoint_file(const std::string& chkdir) const
    {
        return chkdir + "/fllc_" + label();
    }
};

template <typename ActTrait, typename SrcTrait>
void ActModel<ActTrait, SrcTrait>::determine_root_proc(
    amrex::Vector<int>& act_proc_count)
{
    ops::determine_root_proc<ActTrait>(m_data, act_proc_count);
    {
        // Sanity checks
        const auto& linfo = m_data.info();
        const auto& plist = linfo.procs;
        AMREX_ALWAYS_ASSERT(linfo.root_proc > -1);
        AMREX_ALWAYS_ASSERT(plist.find(linfo.root_proc) != plist.end());
    }
}

template <typename ActTrait, typename SrcTrait>
int ActModel<ActTrait, SrcTrait>::num_velocity_points() const
{
    const auto& linfo = m_data.info();
    auto& grid = m_data.grid();

    return (linfo.sample_vel_in_proc) ? grid.vel.size() : 0;
}

} // namespace actuator
} // namespace kynema_sgf

#endif /* ACTUATORMODEL_H */
