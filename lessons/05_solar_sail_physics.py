# %% [markdown]
# # Lesson 05 - Solar sail physics: why structural mass is everything
#
# A perfectly reflecting sail facing the Sun at 1 AU feels pressure 2P, with
# P = S/c ~ 4.54e-6 N/m^2. That is ~9 micro-newtons per square metre.
#
# Figure of merit: characteristic acceleration  a_c = 2 eta P / sigma,
# sigma = total mass / sail area (the "sail loading"). Missions talk in mm/s^2:
#   ~0.05 mm/s^2  : demonstrators (LightSail 2, ~32 m^2, ~5 kg)
#   ~0.1-0.3      : near-term science missions
#   ~1+           : ambitious (solar polar orbiters, non-Keplerian orbits)
# Lightness number beta = a_c / g_sun(1 AU); beta = 1 means SRP balances gravity
# (sigma ~ 1.5 g/m^2 for a perfect sail).
#
# The structure (booms, hub, deployment mechanism) is the part we can optimise.
# As the sail grows, film mass ~ L^2 but boom mass ~ L (and ~L^2 or worse if the
# booms must get stiffer to resist buckling). That trade is where topology
# optimisation earns its keep.

# %%
from _common import OUT
import numpy as np
import matplotlib.pyplot as plt
from sailtopo import sail

print(f"P at 1 AU           = {sail.P_1AU:.3e} N/m^2")
print(f"Solar gravity 1 AU  = {sail.G_1AU:.3e} m/s^2")
print(f"Critical loading    = {sail.SIGMA_CRIT*1e3:.2f} g/m^2 (beta = 1, perfect sail)")
print(f"2.5 um film + Al    = {sail.membrane_areal_density()*1e3:.2f} g/m^2")

# Approximate published numbers - check the papers for exact values!
for name, m, A in [("LightSail 2 (approx.)", 5.0, 32.0), ("NASA ACS3 (approx.)", 16.0, 80.0)]:
    ac = sail.characteristic_acceleration(m, A)
    print(f"{name:22s}: sigma = {m/A*1e3:6.0f} g/m^2, a_c = {ac*1e3:.3f} mm/s^2")

# %% Trade study: a_c vs sail size for different boom technologies
sides = np.linspace(5, 150, 200)
payload = 10.0  # kg
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for lam, label in [(0.02, "20 g/m boom (thin CFRP tape-spring)"),
                   (0.08, "80 g/m boom"),
                   (0.30, "300 g/m boom (truss / heavy)")]:
    ac = []
    frac = []
    for L in sides:
        m = sail.square_sail_mass(L, payload, boom_lin_density_kg_m=lam)
        ac.append(sail.characteristic_acceleration(m["total"], m["area"]))
        frac.append(m["booms"] / m["total"])
    ax[0].plot(sides, np.array(ac) * 1e3, label=label)
    ax[1].plot(sides, frac, label=label)
ax[0].set_xlabel("sail side length [m]"); ax[0].set_ylabel("a_c [mm/s^2]")
ax[0].set_title(f"Characteristic acceleration, payload {payload:.0f} kg")
ax[1].set_xlabel("sail side length [m]"); ax[1].set_ylabel("boom mass / total mass")
ax[1].set_title("Structural mass fraction")
for a in ax:
    a.grid(alpha=0.3); a.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "05_sail_tradeoff.png", dpi=150)
plt.show()

# %% [markdown]
# ## Exercises
# 1. With constant boom linear density, a_c keeps rising with size. What value
#    does it approach as L -> infinity, and what sets that limit?
# 2. A real boom's linear density must grow with length to avoid Euler buckling
#    under membrane tension: P_cr = pi^2 E I / (K L)^2. Make lambda ~ L^2 and redo.
#    Now is there an optimal sail size? This is why boom STRUCTURAL EFFICIENCY
#    (stiffness per unit mass) is what we optimise from lesson 06 on.
# 3. Membrane pretension: the film must be tensioned to stay flat (order
#    ~1-10 N per edge for a 10s-of-metres sail). That tension is the dominant
#    load path into the booms - it is the load case we will optimise in Lesson 06.
