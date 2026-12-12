"""WRF-Chem ASTEM tape reader (module_esm_mesa_tape.F layouts)."""
import collections
import os
# A WRF-Chem ASTEM tape (ESM_ASTEM_TAPE run of the instrumented build): environment variable WRF_ASTEM_TAPE.
TAPE = os.environ.get("WRF_ASTEM_TAPE")


def read(tape=TAPE, step=363, tags=None):
    if not tape:
        raise SystemExit("set WRF_ASTEM_TAPE to a WRF-Chem ASTEM tape, or pass the tape path")
    out = collections.defaultdict(dict)
    for line in open(tape):
        q = line.split()
        tag = q[0]
        if tags and tag not in tags:
            continue
        if tag not in ('AIN', 'BIN', 'SVT', 'SVB', 'FXI', 'FXO', 'PH0', 'PH1', 'PH2', 'PH3', 'AOUT'):
            continue
        st, lev, sub, b = map(int, q[1:5])
        if st != step:
            continue
        out[tag][(lev, sub, b)] = [float(x) for x in q[5:]]
    return out


def ain(v):
    return dict(dt=v[0], t_k=v[1], p_atm=v[2], rh_pc=v[3], ah2o=v[4], keq_gl=v[5:9], keq_ll=v[9:12],
                kp_nh4no3=v[12], kp_nh4cl=v[13], gas=v[14:19])


def bin_(v):
    return dict(state=v[0], jphase=v[1], jhyst=v[2], num=v[3], dp_wet=v[4], water=v[5], mass_dry=v[6],
                kg=v[7:12], kel=v[12:17], ions_s=v[17:26], ions_l=v[26:35], ions_t=v[35:44],
                E_s=v[44:66], E_l=v[66:88], E_t=v[88:110], ep_t=v[110:132], aer_t=v[132:])


def svt(v):
    return dict(t_old=v[0], gas=v[1:6], total=v[6:11])


def sb(v):
    return dict(state=v[0], jphase=v[1], jhyst=v[2], water=v[3], ions_s=v[4:13], ions_l=v[13:22],
                ions_t=v[22:31], E_s=v[31:53], E_l=v[53:75], E_t=v[75:97])


def fxo(v):
    return dict(route=v[0], jphase=v[1], idry3a=v[2], ieqblm=v[3], sfc=v[4:9], df_s=v[9:14], df_l=v[14:19],
                flux_s=v[19:24], flux_l=v[24:29], heff=v[29:34], phi_s=v[34:39], phi_l=v[39:44],
                int_s=v[44:49], int_l=v[49:54], mc=v[54:58], ma=v[58:63], gam=v[63:85], gam_ratio=v[85],
                activity=v[86:108], water=v[108], keq_nh4no3=v[109], keq_nh4cl=v[110], gas=v[111:116],
                ions_s=v[116:125], ions_l=v[125:134], ions_t=v[134:143], E_s=v[143:165], E_l=v[165:187],
                kel=v[187:192])


def ph(v):
    return dict(state=v[0], jphase=v[1], jhyst=v[2], water=v[3], gas=v[4:9], aer_s=v[9:14], aer_l=v[14:19],
                aer_t=v[19:24], ions_s=v[24:33], ions_l=v[33:42], ions_t=v[42:51])
