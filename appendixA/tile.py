"""Reference model for Appendix A: an edge-AI accelerator tile built on the VNWFET library of Chapter 6.

Design variables x = (V, n):
    V : supply voltage [V]
    n : number of processing elements (PEs) in the tile [-] (continuous here, rounded at the end)
Parameters p: technology constants (Chapter 6), PE structure, module and use case.
KPIs: throughput [MAC/s], energy per MAC [J], power [W], temperature [K], area [m^2].
"""
import math

P = dict(
    # technology, single-gate VNWFET library (Chapter 6, Table 6.3 and Worked example 6.E)
    i_on0=4.26e-6,    # on current per wire at V0 [A]                  (Table 6.3)
    i_off0=3.64e-9,   # off current per wire at V0 and T0 [A]          (Table 6.3)
    c_g=20e-18,       # gate capacitance per wire [F]                  (Table 6.3)
    a_w=7.22e-15,     # area per wire, contacts and routing included [m^2]   (Worked example 6.3)
    a_0=0.058e-12,    # fixed area per gate [m^2]                      (Worked example 6.3)
    V0=1.0, T0=300.0, # reference supply [V] and temperature [K]
    V_th=0.30,        # threshold voltage magnitude [V]                (assumed)
    V_th0=0.30,       # threshold at which i_off0 was extracted [V]    (assumed)
    S=0.085,          # subthreshold swing [V/decade]                  (assumed)
    alpha=1.3,        # velocity-saturation index of the alpha-power law (assumed)
    T_L=30.0,         # temperature for an e-fold increase of leakage [K]   (assumed)
    # processing element (4-bit multiply-accumulate, N2C2 type)
    N=4,              # wires per transistor (drive strength X1)
    h=2,              # average fan-out
    c_w=40e-18,       # wiring capacitance per gate output [F]         (assumed)
    k_d=0.69,         # delay factor of an RC step response
    N_g=1440,         # gates per PE, so that the PE area matches Table 6.12 (166.6 um^2)
    L_d=20,           # gates on the critical path                     (assumed)
    act=0.1,          # switching activity per gate per cycle          (assumed)
    # module and use case
    R_th=200.0,       # thermal resistance, die to skin-side ambient [K/W]   (assumed)
    T_amb=308.0,      # ambient: inside the ear, about 35 C [K]
)


def gate(V, p=P):
    """Load capacitance [F], drive current [A] and delay [s] of an average gate."""
    C_L = 2 * p['h'] * p['N'] * p['c_g'] + p['c_w']
    I_on = p['N'] * p['i_on0'] * ((V - p['V_th']) / (p['V0'] - p['V_th']))**p['alpha']
    return C_L, I_on, p['k_d'] * C_L * V / I_on


def temperature(P_dyn, P_leak0, p=P, tol=1e-9):
    """Close the leakage-temperature loop T = T_amb + R_th (P_dyn + P_leak0 exp((T - T0)/T_L))
    by fixed-point iteration. Returns T, or inf if the loop diverges (thermal runaway)."""
    T = p['T_amb']
    for _ in range(200):
        T_new = p['T_amb'] + p['R_th'] * (P_dyn + P_leak0 * math.exp((T - p['T0']) / p['T_L']))
        if abs(T_new - T) < tol:
            return T_new
        if T_new > 1000:
            return math.inf
        T = T_new
    return math.inf


def evaluate(V, n, p=P):
    C_L, I_on, t_g = gate(V, p)
    f = 1 / (p['L_d'] * t_g)                                        # clock [Hz]
    R = n * f                                                       # throughput [MAC/s]
    P_dyn = n * p['act'] * p['N_g'] * C_L * V**2 * f                # dynamic power [W]
    i_off = p['i_off0'] * 10**(-(p['V_th'] - p['V_th0']) / p['S'])  # off current per wire at T0 [A]
    P_leak0 = n * p['N_g'] * p['N'] * i_off * V                     # leakage at T0 [W]
    T = temperature(P_dyn, P_leak0, p)
    P_leak = P_leak0 * math.exp((T - p['T0']) / p['T_L']) if T < math.inf else math.inf
    P_tot = P_dyn + P_leak
    A = n * p['N_g'] * (p['a_0'] + 2 * p['N'] * p['a_w'])          # area [m^2]
    return dict(f=f, R=R, P_dyn=P_dyn, P_leak=P_leak, P=P_tot, T=T,
                E=P_tot / R, A=A, t_g=t_g, C_L=C_L, I_on=I_on)


if __name__ == '__main__':
    r = evaluate(1.0, 1)
    print(f"one PE at 1 V: clock period {1/r['f']*1e12:.0f} ps, area {r['A']*1e12:.1f} um^2")
    for V in [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1]:
        r = evaluate(V, 300)
        print(f"V={V:.1f}  R={r['R']/1e12:5.2f} TMAC/s  P={r['P']*1e3:6.1f} mW  "
              f"T={r['T']-273.15:5.1f} C  E={r['E']*1e15:5.1f} fJ/MAC  A={r['A']*1e6:.3f} mm^2")
