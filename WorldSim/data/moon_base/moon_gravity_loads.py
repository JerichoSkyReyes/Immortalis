"""Moon vs Earth loads for the Jericho moon base.

Edit the numbers at the top and rerun:  python3 moon_gravity_loads.py
Assumptions: g_moon = 1.62 m/s^2 (standard value); regolith bulk density 1734 kg/m^3
(the value used in the Project Chrono CRM lunar example); 20 g/cm^2 is NASA's suggested
solar-particle-event shielding goal (Clowdsley, 2021); 101.3 kPa habitat pressure assumed.
"""
G_EARTH = 9.81
G_MOON = 1.62
RHO_REGOLITH = 1734.0          # kg/m^3
SHIELD_GOAL_G_CM2 = 20.0       # g/cm^2
HAB_PRESSURE_KPA = 101.3
MASSES_KG = [1, 66, 100, 1000, 10000]   # 66 kg = RASSOR excavator mass
BURIAL_DEPTHS_M = [0.5, 1, 2, 3, 5]

print("Weight (newtons)")
print(f"{'mass kg':>10} {'Earth N':>10} {'Moon N':>10} {'ratio':>8}")
for m in MASSES_KG:
    print(f"{m:>10} {m*G_EARTH:>10.1f} {m*G_MOON:>10.1f} {G_MOON/G_EARTH:>8.3f}")

depth_m = SHIELD_GOAL_G_CM2 * 10.0 / RHO_REGOLITH  # g/cm^2 -> kg/m^2 is x10
print(f"\nRegolith depth for {SHIELD_GOAL_G_CM2:.0f} g/cm^2 shielding: {depth_m*100:.1f} cm")

print("\nRegolith cover pressure on a habitat roof vs inside pressure")
print(f"{'depth m':>8} {'Moon kPa':>10} {'Earth kPa':>10} {'hab kPa':>9} {'net outward kPa':>16}")
for d in BURIAL_DEPTHS_M:
    moon = RHO_REGOLITH * G_MOON * d / 1000
    earth = RHO_REGOLITH * G_EARTH * d / 1000
    print(f"{d:>8} {moon:>10.1f} {earth:>10.1f} {HAB_PRESSURE_KPA:>9.1f} {HAB_PRESSURE_KPA-moon:>16.1f}")
print("\nTakeaway: regolith cover does not hold air in; the hull must be a pressure vessel.")
