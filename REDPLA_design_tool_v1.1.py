#!/usr/bin/env python3
"""
REDPLA_design_tool_v1.1.py
Planetary reducer with internal Rolling Element Eccentric Drive (REED)

Kinematics (convention of the Robotics 2026 paper, Eq. 2)
---------------------------------------------------------
REED stage : wave generator (crank) = input (motor)
             cage                   = fixed
             gear (bore of the sun) = output
             i_RE = w_wg / w_gear = -z_g   with N_r = z_g + 1 rollers (output reverses)
                                  = +z_g   with N_r = z_g - 1 rollers
             z_g = number of lobes ("teeth") of the REED gear profile.
             Fritsch et al. (2023, 2024) use gear fixed / cage as output instead:
             i_F = 1 - i_RE = +N_r or -N_r, i.e. |i_F| = number of rollers.
Planetary  : sun = input (driven by the REED gear), ring = fixed, carrier = output
             i_PL = 1 + Zr / Zs
Total      : i_TOT = i_RE * i_PL   (negative = output turns opposite to the motor)

Changes from v1.0
-----------------
1. REED ratio: the user gives |i_RE| = z_g and chooses N_r = z_g + 1 or z_g - 1.
   v1.0 took the number of rollers as the ratio, which holds only with the
   gear fixed and the cage as output, not for the cage-fixed REDPLA layout.
2. Total ratio = i_RE * i_PL, with its sign (v1.0: planetary ratio * rollers).
3. Planet counts: assembly condition (Zs + Zr) / Np integer (paper Eq. 7) and
   no contact between the tip circles of neighbouring planets
   (v1.0 used (Zr - Zs) % Np, which rejects e.g. Np = 6 for Zs = 40, Zr = 86).
4. REED fit: checked against the sun ROOT diameter m (Zs - 2.5) minus a wall,
   not against the sun pitch diameter.
5. New checks: ring root inside Rmax (Rmax was asked but unused in v1.0),
   cage thickness < 2 (b - e), rollers not touching, gear profile without
   loops (undercut).
6. Roller centres computed exactly (wave generator centre on +x) instead of
   the nearest sampled point of the rolling locus.
7. Ready to be packed as a stand-alone .exe (see build_exe.bat): the window
   stays open at the end and after an error, and each plot says to close it
   to continue.
"""

import sys
import traceback
import math
import numpy as np
import matplotlib

FROZEN = getattr(sys, "frozen", False)      # True when run as the .exe
if FROZEN:
    matplotlib.use("TkAgg")

import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch
from matplotlib.lines import Line2D


# ============================================================
# --------------------- BASIC UTILITIES ----------------------
# ============================================================

def circle_xy(x, y, r, n=300):
    t = np.linspace(0, 2*np.pi, n)
    return x + r*np.cos(t), y + r*np.sin(t)


def show():
    """Show the current figure; the program continues when it is closed."""
    print("  (close the figure window to continue)")
    plt.show()


def ask_number(prompt, cast=float, default=None, lo=None, hi=None):
    """Ask for a number until a valid one is typed. Blank -> default."""
    hint = f" [{default}]" if default is not None else ""
    while True:
        txt = input(f"{prompt}{hint}: ").strip()
        if txt == "" and default is not None:
            return cast(default)
        try:
            v = cast(txt)
        except ValueError:
            print("  Not a valid number, try again.")
            continue
        if lo is not None and v < lo:
            print(f"  Value must be >= {lo}.")
            continue
        if hi is not None and v > hi:
            print(f"  Value must be <= {hi}.")
            continue
        return v


def valid_planet_counts(Zs, Zp, Zr, m, n_max=12):
    """Planet counts that can be assembled and do not clash.

    Assembly (equally spaced planets, ring fixed): (Zs + Zr) / Np integer.
    Adjacency: centre distance of neighbouring planets 2 a_c sin(pi/Np)
               larger than the planet tip diameter m (Zp + 2).
    """
    a_c = m * (Zs + Zp) / 2
    d_tip = m * (Zp + 2)
    valid = []
    for n in range(2, n_max + 1):
        if (Zs + Zr) % n != 0:
            continue
        if 2 * a_c * math.sin(math.pi / n) <= d_tip:
            continue
        valid.append(n)
    return valid


# ============================================================
# ------------------ PLANETARY STAGE DESIGN ------------------
# ============================================================

def planetary_design():

    while True:
        print("\n=== PLANETARY STAGE DESIGN ===")
        print("Sun = input (carries the REED gear), ring = fixed, carrier = output\n")

        Rmax = ask_number("Maximum external reducer radius [mm]", lo=1e-6)
        i_plan = ask_number("Desired planetary ratio (3-9)")
        if not 3 <= i_plan <= 9:
            print("Invalid ratio.")
            continue

        m = ask_number("Gear module m [mm]", lo=1e-6)
        Zr = ask_number("Ring gear teeth Zr", int, lo=20)

        r_ring_root = m * (Zr + 2.5) / 2
        if r_ring_root >= Rmax:
            print(f"Ring root radius {r_ring_root:.2f} mm >= Rmax = {Rmax:.2f} mm: "
                  "reduce m or Zr, or increase Rmax.")
            continue
        print(f"Ring root radius {r_ring_root:.2f} mm -> radial rim available "
              f"{Rmax - r_ring_root:.2f} mm")

        solutions = []
        for Zs in range(8, Zr - 8):
            ratio = 1 + Zr / Zs
            if abs(ratio - i_plan) < 0.2:
                Zp = (Zr - Zs) / 2
                if Zp.is_integer():
                    Zp = int(Zp)
                    Np_ok = valid_planet_counts(Zs, Zp, Zr, m)
                    solutions.append((Zs, Zr, Zp, ratio, Np_ok))

        if not solutions:
            print("No feasible gear combinations.")
            continue
        if not any(s[4] for s in solutions):
            print("No combination can be assembled with equally spaced planets.")
            continue

        print("\nPossible solutions:")
        for k, s in enumerate(solutions):
            planets = str(s[4]) if s[4] else "none (cannot be assembled)"
            print(f"{k+1}: Sun={s[0]}, Ring={s[1]}, Planet={s[2]}, "
                  f"Ratio={s[3]:.4f}, Planets={planets}")

        while True:
            idx = ask_number("Select solution index", int,
                             lo=1, hi=len(solutions)) - 1
            if solutions[idx][4]:
                break
            print("This solution has no valid planet count, choose another one.")
        Zs, Zr, Zp, ratio, valid_Np = solutions[idx]

        print(f"Valid numbers of planets: {valid_Np}")
        while True:
            Np = ask_number("Select number of planets", int)
            if Np in valid_Np:
                break
            print(f"Invalid. Choose one of: {valid_Np}")

        r_sun = Zs * m / 2
        r_ring = Zr * m / 2
        r_carrier = (Zs + Zp) * m / 2
        r_planet = Zp * m / 2
        r_sun_root = m * (Zs - 2.5) / 2

        fig, ax = plt.subplots(figsize=(8, 8))
        ax.set_aspect("equal")

        ax.plot(*circle_xy(0, 0, Rmax), ":", color="gray", lw=1)
        ax.plot(*circle_xy(0, 0, r_ring), "k", lw=2)
        ax.plot(*circle_xy(0, 0, r_sun), "b", lw=2)
        ax.plot(*circle_xy(0, 0, r_sun_root), "b--", lw=1)
        ax.plot(*circle_xy(0, 0, r_carrier), "orange", lw=2)

        for k in range(Np):
            ang = 2 * np.pi * k / Np
            xp, yp = r_carrier * np.cos(ang), r_carrier * np.sin(ang)
            ax.fill(*circle_xy(xp, yp, r_planet), "lightgreen", alpha=0.7)

        ax.legend(handles=[
            Line2D([], [], color="gray", ls=":", label="Rmax"),
            Line2D([], [], color="k", label="Ring gear (pitch)"),
            Line2D([], [], color="b", label="Sun gear (pitch)"),
            Line2D([], [], color="b", ls="--", label="Sun gear (root)"),
            Line2D([], [], color="orange", label="Carrier"),
            Patch(facecolor="lightgreen", label="Planet gears")
        ])

        ax.set_title(f"Planetary Stage Geometry  (i_PL = {ratio:.4f})")
        show()

        if input("Confirm planetary stage? (y/n): ").lower() == "y":
            return {
                "Zs": Zs,
                "Zr": Zr,
                "Zp": Zp,
                "m": m,
                "Np": Np,
                "Rmax": Rmax,
                "r_sun": r_sun,
                "r_sun_root": r_sun_root,
                "r_ring": r_ring,
                "r_ring_root": r_ring_root,
                "r_carrier": r_carrier,
                "r_planet": r_planet,
                "ratio": ratio
            }


# ============================================================
# ------------ ROLLING ELEMENT ECCENTRIC DRIVE ----------------
# ============================================================

def reed_geometry(z_g, N_r, a, b, e, pts_per_lobe=400):
    """Rolling locus, gear profile and roller centres.

    Wave generator centre at (e, 0); roller centres at distance a + b from it.
    In the gear frame the roller centre follows
        c(beta) = e cos(beta) + sqrt((a+b)^2 - e^2 sin^2(beta)),  angle beta / z_g,
    and the gear profile is this locus offset outwards by b (z_g lobes).
    """
    rd = a + b
    beta = np.linspace(0, 2 * np.pi * z_g, pts_per_lobe * z_g + 1)
    h = e * np.sin(beta)
    s = np.sqrt(rd ** 2 - h ** 2)
    c = e * np.cos(beta) + s
    phi = beta / z_g

    xc = c * np.cos(phi)
    yc = c * np.sin(phi)

    A = h * (1 + e * np.cos(beta) / s)
    XN = (c / z_g) * np.cos(phi) - A * np.sin(phi)
    YN = (c / z_g) * np.sin(phi) + A * np.cos(phi)
    mod = np.sqrt(XN ** 2 + YN ** 2)
    x = xc + b * (XN / mod)
    y = yc + b * (YN / mod)

    # Roller centres: equally spaced in the (fixed) cage, crank along +x.
    th = 2 * np.pi * np.arange(N_r) / N_r
    cr = e * np.cos(th) + np.sqrt(rd ** 2 - (e * np.sin(th)) ** 2)
    rollers = [(float(r * np.cos(t)), float(r * np.sin(t))) for r, t in zip(cr, th)]

    # Signed curvature of the rolling locus (CCW: > 0 means centre towards
    # the axis). Where it is < 0 the outward offset by b forms a loop if the
    # radius of curvature is smaller than b (undercut profile).
    dx = np.gradient(xc, beta)
    dy = np.gradient(yc, beta)
    ddx = np.gradient(dx, beta)
    ddy = np.gradient(dy, beta)
    kappa = (dx * ddy - dy * ddx) / (dx ** 2 + dy ** 2) ** 1.5
    neg = kappa < 0
    rho_concave = 1.0 / np.max(-kappa[neg]) if neg.any() else np.inf

    return {
        "profile_x": x, "profile_y": y,
        "rolling_x": xc, "rolling_y": yc,
        "rollers": rollers,
        "rho_concave": rho_concave,
    }


def reed_checks(z_g, N_r, a, b, e, hc, wall, D_root, rho_concave):
    """Return (problems, report) for a REED stage."""
    problems, report = [], []

    R_prof_max = a + e + 2 * b          # lobe tip of the gear profile
    R_prof_min = a - e + 2 * b          # valley of the gear profile
    R_root = D_root / 2
    wall_avail = R_root - R_prof_max
    report.append(f"Gear profile radius            : {R_prof_min:.2f} - {R_prof_max:.2f} mm")
    report.append(f"Wall to sun tooth root         : {wall_avail:.2f} mm (required {wall:.2f})")
    if wall_avail < wall:
        problems.append(f"REED does not fit inside the sun: profile outer diameter "
                        f"{2*R_prof_max:.2f} mm + 2 x wall {wall:.2f} mm > sun root "
                        f"diameter {D_root:.2f} mm.")

    gap = b - e - hc / 2                 # cage to wave generator = cage to gear valley
    report.append(f"Cage clearance (each side)     : {gap:.2f} mm "
                  f"(cage thickness must be < 2(b-e) = {2*(b-e):.2f} mm)")
    if gap <= 0:
        problems.append(f"Cage too thick: it touches the wave generator and the gear "
                        f"profile; use hc < {2*(b-e):.2f} mm or a smaller e.")

    web = 2 * (a + b - e) * math.sin(math.pi / N_r) - 2 * b
    report.append(f"Min gap between rollers        : {web:.2f} mm")
    if web <= 0:
        problems.append("Rollers touch each other: fewer rollers, smaller b or larger a.")

    if np.isfinite(rho_concave):
        tip = rho_concave - b
        report.append(f"Gear tooth tip radius          : {tip:.2f} mm "
                      f"(locus radius {rho_concave:.2f} - roller radius {b:.2f})")
        if tip <= 0:
            problems.append("Gear profile has loops (undercut): the roller radius b exceeds "
                            "the concave radius of the rolling locus; reduce b or e, or increase a.")
    else:
        report.append("Gear tooth tip radius          : rounded (locus convex everywhere)")

    return problems, report


def reed_design(D_root):

    while True:
        print("\n=== ROLLING ELEMENT ECCENTRIC DRIVE (REED) ===")
        print("Wave generator = input (motor), cage = fixed, gear = output (bore of the sun)")
        print(f"Sun root diameter: {D_root:.2f} mm\n")

        z_g = ask_number("REED ratio |i_RE| = number of gear lobes z_g", int, lo=3)
        print(f"  1: N_r = z_g + 1 = {z_g + 1} rollers -> i_RE = -{z_g} (output reverses)")
        print(f"  2: N_r = z_g - 1 = {z_g - 1} rollers -> i_RE = +{z_g}")
        opt = ask_number("Roller arrangement (1/2)", int, default=1, lo=1, hi=2)
        if opt == 1:
            N_r, i_RE = z_g + 1, -z_g
        else:
            N_r, i_RE = z_g - 1, +z_g

        b = ask_number("Roller radius b [mm]", lo=1e-6)
        e = ask_number("Eccentricity e [mm]", lo=1e-6)
        if e >= b:
            print("Eccentricity must be smaller than the roller radius (e < b).")
            continue
        a = ask_number("Wave generator radius a [mm]", lo=1e-6)
        print(f"  (cage thickness must be < 2(b - e) = {2*(b - e):.2f} mm)")
        hc = ask_number("Cage thickness [mm]", lo=1e-6)
        wall = ask_number("Minimum wall between REED profile and sun tooth root [mm]",
                          default=1.0, lo=0.0)

        geo = reed_geometry(z_g, N_r, a, b, e)
        problems, report = reed_checks(z_g, N_r, a, b, e, hc, wall, D_root,
                                       geo["rho_concave"])

        print(f"\nREED: z_g = {z_g}, N_r = {N_r}, i_RE = {i_RE:+d}")
        for line in report:
            print("  " + line)
        if problems:
            print("\nThe REED stage is not feasible:")
            for p in problems:
                print("  - " + p)
            continue

        Rsep_m = a + b
        Rsep_out = Rsep_m + hc / 2
        Rsep_in = Rsep_m - hc / 2

        # ---------------- Plot REED ----------------
        fig, ax = plt.subplots(figsize=(8, 8))
        ax.set_aspect("equal")

        ax.plot(*circle_xy(0, 0, D_root / 2), "--", color="steelblue", lw=1,
                label="Sun tooth root")
        ax.plot(geo["profile_x"], geo["profile_y"], lw=2, color="blue",
                label=f"REED gear profile (z_g = {z_g})")
        ax.plot(geo["rolling_x"], geo["rolling_y"], "--", color="orange",
                label="Rolling locus")

        ax.add_patch(Circle((e, 0), a, fill=False,
                            ec="purple", lw=2, label="Wave generator"))

        ax.add_patch(Circle((0, 0), Rsep_out, fill=False,
                            ec="black", label="Cage (outer)"))
        ax.add_patch(Circle((0, 0), Rsep_in, fill=False,
                            ec="black", label="Cage (inner)"))

        for k, (xr, yr) in enumerate(geo["rollers"]):
            ax.add_patch(Circle((xr, yr), b, fill=False, ec="red",
                                label=f"Rollers (N_r = {N_r})" if k == 0 else None))

        ax.legend(loc="upper right", fontsize=8)
        ax.set_title(f"Rolling Element Eccentric Drive  (i_RE = {i_RE:+d})")
        show()

        if input("Confirm REED stage? (y/n): ").lower() == "y":
            return {
                "z_g": z_g,
                "N_r": N_r,
                "i_RE": i_RE,
                "ecc": e,
                "roller_radius": b,
                "profile_x": geo["profile_x"],
                "profile_y": geo["profile_y"],
                "rolling_x": geo["rolling_x"],
                "rolling_y": geo["rolling_y"],
                "rollers": geo["rollers"],
                "Rsep_out": Rsep_out,
                "Rsep_in": Rsep_in,
                "wave_radius": a,
                "cage_thickness": hc,
                "R_profile_max": a + e + 2 * b,
                "wall": D_root / 2 - (a + e + 2 * b)
            }


# ============================================================
# -------------------- FINAL ASSEMBLY -------------------------
# ============================================================

def plot_full_assembly(planet, reed):

    total_ratio = reed["i_RE"] * planet["ratio"]

    fig, ax = plt.subplots(figsize=(9, 9))
    ax.set_aspect("equal")

    ax.plot(*circle_xy(0, 0, planet["r_ring"]), "k", lw=2)
    ax.plot(*circle_xy(0, 0, planet["r_sun"]), "b", lw=2)
    ax.plot(*circle_xy(0, 0, planet["r_sun_root"]), "--", color="steelblue", lw=1)
    ax.plot(*circle_xy(0, 0, planet["r_carrier"]), "orange", lw=1.5)

    for k in range(planet["Np"]):
        ang = 2 * np.pi * k / planet["Np"]
        xp, yp = planet["r_carrier"] * np.cos(ang), planet["r_carrier"] * np.sin(ang)
        ax.fill(*circle_xy(xp, yp, planet["r_planet"]),
                "lightgreen", alpha=0.6)

    ax.plot(reed["profile_x"], reed["profile_y"],
            color="blue", lw=2)

    ax.add_patch(Circle((reed["ecc"], 0), reed["wave_radius"],
                        fill=False, ec="purple", lw=2))

    ax.add_patch(Circle((0, 0), reed["Rsep_out"], fill=False, ec="black"))
    ax.add_patch(Circle((0, 0), reed["Rsep_in"], fill=False, ec="black"))

    for (xr, yr) in reed["rollers"]:
        ax.add_patch(Circle((xr, yr),
                            reed["roller_radius"],
                            fill=False, ec="red"))

    ax.plot(0, 0, "ko")
    ax.plot(reed["ecc"], 0, "ro")

    ax.legend(
        handles=[
            Line2D([], [], color="k", label="Ring gear"),
            Line2D([], [], color="b", label="Sun gear / REED gear profile"),
            Line2D([], [], color="steelblue", ls="--", label="Sun tooth root"),
            Line2D([], [], color="orange", label="Carrier"),
            Patch(facecolor="lightgreen", label="Planet gears"),
            Patch(edgecolor="red", fill=False, label="REED rollers"),
            Patch(edgecolor="black", fill=False, label="REED cage"),
            Line2D([], [], color="purple", label="Wave generator"),
            Line2D([], [], marker="o", color="k", label="Sun center"),
            Line2D([], [], marker="o", color="r", label="Wave generator center")
        ],
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        borderaxespad=0.0,
        frameon=True
    )
    ax.set_title(f"Planetary + REED Integrated Assembly  (i_TOT = {total_ratio:+.2f})")
    plt.tight_layout()
    show()


# ============================================================
# --------------------------- MAIN ---------------------------
# ============================================================

def main():

    print("\n=== REDPLA DESIGN TOOL v1.1 ===\n")

    # --- First complete design pass ---
    planet = planetary_design()
    reed = reed_design(2 * planet["r_sun_root"])

    while True:
        print("\n--- CURRENT OVERALL ASSEMBLY ---")
        plot_full_assembly(planet, reed)

        print("\nDo you want to modify any stage?")
        print("  P -> Planetary stage")
        print("  R -> REED stage")
        print("  N -> No, finalise design")

        choice = input("Selection (P/R/N): ").strip().upper()

        if choice == "P":
            print("\n--- Re-designing planetary stage ---")
            planet = planetary_design()
            # REED must still fit inside the sun -> re-check with the new sun root
            reed = reed_design(2 * planet["r_sun_root"])

        elif choice == "R":
            print("\n--- Re-designing REED stage ---")
            reed = reed_design(2 * planet["r_sun_root"])

        elif choice == "N":
            break

        else:
            print("Invalid selection, please choose P, R or N.")

    # ========================================================
    # ---------------- FINAL DESIGN SUMMARY ------------------
    # ========================================================

    total_ratio = reed["i_RE"] * planet["ratio"]

    print("\n================ FINAL DESIGN SUMMARY ================\n")

    print("PLANETARY STAGE (sun in, ring fixed, carrier out):")
    print(f" Sun gear teeth (Zs)        : {planet['Zs']}")
    print(f" Ring gear teeth (Zr)       : {planet['Zr']}")
    print(f" Planet gear teeth (Zp)     : {planet['Zp']}")
    print(f" Number of planets          : {planet['Np']}")
    print(f" Gear module                : {planet['m']} mm")
    print(f" Sun pitch radius           : {planet['r_sun']:.2f} mm")
    print(f" Sun root radius            : {planet['r_sun_root']:.2f} mm")
    print(f" Carrier radius             : {planet['r_carrier']:.2f} mm")
    print(f" Ring root radius           : {planet['r_ring_root']:.2f} mm "
          f"(Rmax {planet['Rmax']:.2f} mm)")
    print(f" Planetary ratio i_PL       : {planet['ratio']:.4f}\n")

    print("ROLLING ELEMENT ECCENTRIC DRIVE (wave generator in, cage fixed, gear out):")
    print(f" Gear lobes (z_g)           : {reed['z_g']}")
    print(f" Number of rollers (N_r)    : {reed['N_r']}")
    print(f" REED ratio i_RE            : {reed['i_RE']:+d}"
          + ("  (output reverses)" if reed["i_RE"] < 0 else ""))
    print(f"   (gear fixed / cage out, as in Fritsch et al.: 1 - i_RE = {1 - reed['i_RE']:+d})")
    print(f" Roller radius              : {reed['roller_radius']} mm")
    print(f" Eccentricity               : {reed['ecc']} mm")
    print(f" Wave generator radius      : {reed['wave_radius']} mm")
    print(f" Cage outer radius          : {reed['Rsep_out']:.2f} mm")
    print(f" Cage inner radius          : {reed['Rsep_in']:.2f} mm")
    print(f" Gear profile outer radius  : {reed['R_profile_max']:.2f} mm")
    print(f" Wall to sun tooth root     : {reed['wall']:.2f} mm\n")

    print("OVERALL REDUCER:")
    print(f" Total ratio i_TOT = i_RE * i_PL : {total_ratio:+.4f}")
    print(f" |i_TOT|                         : {abs(total_ratio):.4f}")
    if total_ratio < 0:
        print(" Output (carrier) turns opposite to the motor.")
    else:
        print(" Output (carrier) turns in the same direction as the motor.")
    print("\n======================================================")


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, EOFError):
        print("\nAborted.")
    except Exception:
        print("\nUnexpected error:")
        traceback.print_exc()
    finally:
        if FROZEN:                       # keep the .exe window open
            try:
                input("\nPress Enter to close...")
            except (EOFError, KeyboardInterrupt):
                pass
