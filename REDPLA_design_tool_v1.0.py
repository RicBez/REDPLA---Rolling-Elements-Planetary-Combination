#!/usr/bin/env python3
"""
REDPLA_design_tool_v1.0.py
Planetary reducer with internal Rolling Element Eccentric Drive (REED)
"""

import numpy as np
import math
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch
from matplotlib.lines import Line2D


# ============================================================
# --------------------- BASIC UTILITIES ----------------------
# ============================================================

def circle_xy(x, y, r, n=300):
    t = np.linspace(0, 2*np.pi, n)
    return x + r*np.cos(t), y + r*np.sin(t)


def valid_planet_counts(s, p, r):
    max_planets = 8
    valid = []
    for n in range(2, max_planets + 1):
        if (r - s) % n == 0:
            valid.append(n)
    return valid


# ============================================================
# ------------------ PLANETARY STAGE DESIGN ------------------
# ============================================================

def planetary_design():

    while True:
        print("\n=== PLANETARY STAGE DESIGN ===\n")

        Rmax = float(input("Maximum external reducer radius [mm]: "))
        i_plan = float(input("Desired planetary ratio (3–9): "))
        if not 3 <= i_plan <= 9:
            print("Invalid ratio.")
            continue

        m = float(input("Gear module m [mm]: "))
        Zr = int(input("Ring gear teeth Zr: "))

        solutions = []
        for Zs in range(8, Zr - 8):
            ratio = 1 + Zr / Zs
            if abs(ratio - i_plan) < 0.2:
                Zp = (Zr - Zs) / 2
                if Zp.is_integer():
                    solutions.append((Zs, Zr, int(Zp), ratio))

        if not solutions:
            print("No feasible gear combinations.")
            continue

        print("\nPossible solutions:")
        for i, s in enumerate(solutions):
            print(
                f"{i+1}: Sun={s[0]}, Ring={s[1]}, Planet={s[2]}, Ratio={s[3]:.2f}"
            )

        idx = int(input("Select solution index: ")) - 1
        Zs, Zr, Zp, ratio = solutions[idx]

        valid_Np = valid_planet_counts(Zs, Zp, Zr)
        print(f"Valid numbers of planets: {valid_Np}")

        while True:
            Np = int(input("Select number of planets: "))
            if Np in valid_Np:
                break
            print(f"Invalid. Choose one of: {valid_Np}")

        r_sun = Zs * m / 2
        r_ring = Zr * m / 2
        r_carrier = (Zs + Zp) * m / 2
        r_planet = Zp * m / 2

        fig, ax = plt.subplots(figsize=(8, 8))
        ax.set_aspect("equal")

        ax.plot(*circle_xy(0, 0, r_ring), "k", lw=2)
        ax.plot(*circle_xy(0, 0, r_sun), "b", lw=2)
        ax.plot(*circle_xy(0, 0, r_carrier), "orange", lw=2)

        for i in range(Np):
            ang = 2 * np.pi * i / Np
            xp, yp = r_carrier * np.cos(ang), r_carrier * np.sin(ang)
            ax.fill(*circle_xy(xp, yp, r_planet), "lightgreen", alpha=0.7)

        ax.legend(handles=[
            Line2D([], [], color="k", label="Ring gear"),
            Line2D([], [], color="b", label="Sun gear"),
            Line2D([], [], color="orange", label="Carrier"),
            Patch(facecolor="lightgreen", label="Planet gears")
        ])

        ax.set_title("Planetary Stage Geometry")
        plt.show()

        if input("Confirm planetary stage? (y/n): ").lower() == "y":
            return {
                "Zs": Zs,
                "Zr": Zr,
                "Zp": Zp,
                "m": m,
                "Np": Np,
                "r_sun": r_sun,
                "r_ring": r_ring,
                "r_carrier": r_carrier,
                "r_planet": r_planet,
                "ratio": ratio
            }


# ============================================================
# ------------ ROLLING ELEMENT ECCENTRIC DRIVE ----------------
# ============================================================

def reed_design(D_available):

    while True:
        print("\n=== ROLLING ELEMENT ECCENTRIC DRIVE ===\n")
        print(f"Available internal diameter: {D_available:.2f} mm")

        i = int(input("REED ratio (number of rollers): "))
        b = float(input("Roller radius b [mm]: "))
        e = float(input("Eccentricity e [mm]: "))
        a = float(input("Wave generator radius a [mm]: "))
        hc = float(input("Cage thickness [mm]: "))

        z = i - 1
        rd = a + b

        if 2 * (rd + e + b) > D_available:
            print("REED does not fit inside sun gear.")
            continue

        Rsep_m = rd
        Rsep_out = Rsep_m + hc / 2
        Rsep_in = Rsep_m - hc / 2

        beta = np.linspace(0, 2 * np.pi * i, 2000)
        h = e * np.sin(beta)
        c = e * np.cos(beta) + np.sqrt((a + b) ** 2 - h ** 2)

        xc = c * np.cos(beta / z)
        yc = c * np.sin(beta / z)

        XN = (c / z) * np.cos(beta / z) \
             + h * (1 + e * np.cos(beta) / np.sqrt((a + b) ** 2 - h ** 2)) * (-np.sin(beta / z))
        YN = (c / z) * np.sin(beta / z) \
             + h * (1 + e * np.cos(beta) / np.sqrt((a + b) ** 2 - h ** 2)) * (np.cos(beta / z))

        mod = np.sqrt(XN**2 + YN**2)
        x = xc + b * (XN / mod)
        y = yc + b * (YN / mod)

        # ----- CORRECT ROLLER ANGULAR DISTRIBUTION -----
        locus_angle = np.unwrap(np.arctan2(yc, xc))
        target_angles = np.linspace(0, 2*np.pi, i, endpoint=False)

        roller_centers = []
        for ang in target_angles:
            idx = np.argmin(np.abs(locus_angle - ang))
            roller_centers.append((xc[idx], yc[idx]))

        # ---------------- Plot REED ----------------
        fig, ax = plt.subplots(figsize=(8, 8))
        ax.set_aspect("equal")

        ax.plot(x, y, lw=2, color="blue", label="REED gear profile")
        ax.plot(xc, yc, "--", color="orange", label="Rolling locus")

        ax.add_patch(Circle((e, 0), a, fill=False,
                            ec="purple", lw=2, label="Wave generator"))

        ax.add_patch(Circle((0, 0), Rsep_out, fill=False,
                            ec="black", label="Cage (outer)"))
        ax.add_patch(Circle((0, 0), Rsep_in, fill=False,
                            ec="black", label="Cage (inner)"))

        for (xr, yr) in roller_centers:
            ax.add_patch(Circle((xr, yr), b, fill=False, ec="red"))

        ax.legend()
        ax.set_title("Rolling Element Eccentric Drive")
        plt.show()

        if input("Confirm REED stage? (y/n): ").lower() == "y":
            return {
                "ratio": i,
                "ecc": e,
                "roller_radius": b,
                "profile_x": x,
                "profile_y": y,
                "rolling_x": xc,
                "rolling_y": yc,
                "rollers": roller_centers,
                "Rsep_out": Rsep_out,
                "Rsep_in": Rsep_in,
                "wave_radius": a
            }


# ============================================================
# -------------------- FINAL ASSEMBLY -------------------------
# ============================================================

def plot_full_assembly(planet, reed):

    fig, ax = plt.subplots(figsize=(9, 9))
    ax.set_aspect("equal")

    ax.plot(*circle_xy(0, 0, planet["r_ring"]), "k", lw=2)
    ax.plot(*circle_xy(0, 0, planet["r_sun"]), "b", lw=2)
    ax.plot(*circle_xy(0, 0, planet["r_carrier"]), "orange", lw=1.5)

    for i in range(planet["Np"]):
        ang = 2 * np.pi * i / planet["Np"]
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
    plt.tight_layout()
    ax.set_title("Planetary + REED Integrated Assembly")
    plt.show()


# ============================================================
# --------------------------- MAIN ---------------------------
# ============================================================

if __name__ == "__main__":

    print("\n=== REDPLA DESIGN TOOL ===\n")

    # --- First complete design pass ---
    planet = planetary_design()
    reed = reed_design(2 * planet["r_sun"])

    while True:
        print("\n--- CURRENT OVERALL ASSEMBLY ---")
        plot_full_assembly(planet, reed)

        print("\nDo you want to modify any stage?")
        print("  P → Planetary stage")
        print("  R → REED stage")
        print("  N → No, finalise design")

        choice = input("Selection (P/R/N): ").strip().upper()

        if choice == "P":
            print("\n--- Re-designing planetary stage ---")
            planet = planetary_design()
            # REED must still fit inside the sun → re-check with new sun radius
            reed = reed_design(2 * planet["r_sun"])

        elif choice == "R":
            print("\n--- Re-designing REED stage ---")
            reed = reed_design(2 * planet["r_sun"])

        elif choice == "N":
            break

        else:
            print("Invalid selection, please choose P, R or N.")

    # ========================================================
    # ---------------- FINAL DESIGN SUMMARY ------------------
    # ========================================================

    print("\n================ FINAL DESIGN SUMMARY ================\n")

    print("PLANETARY STAGE:")
    print(f" Sun gear teeth (Zs)        : {planet['Zs']}")
    print(f" Ring gear teeth (Zr)       : {planet['Zr']}")
    print(f" Planet gear teeth (Zp)     : {planet['Zp']}")
    print(f" Number of planets          : {planet['Np']}")
    print(f" Gear module                : {planet['m']} mm")
    print(f" Sun pitch radius           : {planet['r_sun']:.2f} mm")
    print(f" Carrier radius             : {planet['r_carrier']:.2f} mm")
    print(f" Planetary reduction ratio  : {planet['ratio']:.4f}\n")

    print("ROLLING ELEMENT ECCENTRIC DRIVE (REED):")
    print(f" Number of rollers          : {reed['ratio']}")
    print(f" Roller radius              : {reed['roller_radius']} mm")
    print(f" Eccentricity               : {reed['ecc']} mm")
    print(f" Wave generator radius      : {reed['wave_radius']} mm")
    print(f" Cage outer radius          : {reed['Rsep_out']:.2f} mm")
    print(f" Cage inner radius          : {reed['Rsep_in']:.2f} mm\n")

    total_ratio = planet["ratio"] * reed["ratio"]

    print("OVERALL REDUCER:")
    print(f" Total reduction ratio      : {total_ratio:.4f}")
    print("\n======================================================")


