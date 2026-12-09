/*
 * Thin C ABI adapter for NCSolver 3.7.3+ External LDL^T SMO bypass injection.
 * Physically decoupled from header-only core (smo_*.hpp) for zero-copy internal integration.
 */

#include "NcsLdlSmoExport.h"
#include "smo_driver.hpp"

extern "C" __attribute__((visibility("default")))
int ncs_ldl_external_smo(const NcsLdlSmoInput* input, NcsLdlSmoResult** out,
                         const NcsLdlSmoContext* ctx) {
    if (!out) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    *out = nullptr;
    try {
        return ncs_ext_smo::RunExternalSmo(input, out, ctx);
    } catch (...) {
        if (*out) {
            std::free(*out);
            *out = nullptr;
        }
        return NCS_LDL_RETCODE_INTERNAL_ERROR;
    }
}
