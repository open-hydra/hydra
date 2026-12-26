"""[MOSE-Coupled-Wall] pyrolysis-gas of test/coupled-307-n2stag (generate.py --fixed-ypg, and the 502 deck's injectant):
TACOT's pyrolysis elements (mole C 0.206, H 0.679, O 0.115, from ATC 2.x) in chemical equilibrium at 2000 K,
101325 Pa among the species of n2stag-gas.yaml (N2 0). The partners of the coupled deck blow pyrolysis-gas.dat instead,
the same equilibrium at every T_w (hydra tools/pyrolysis_gas_table.py, README.md)."""
import sys
import cantera as ct

gas = ct.Solution(sys.argv[1] if len(sys.argv) > 1 else "n2stag-gas.yaml")
x = {"CO": 0.115, "C2H2": 0.091 / 2, "H2": (0.679 - 0.091) / 2}     # the element totals, any split
gas.TPX = 2000.0, ct.one_atm, x
gas.equilibrate("TP")
y = gas.Y
print("species  ", " ".join("%-10s" % s for s in gas.species_names))
print("Y (2000 K)", " ".join("%.8f" % v for v in y))
print("sum %.17g" % sum(y))
for T in (1000.0, 1500.0, 2000.0, 2500.0):
    gas.TPY = T, ct.one_atm, y
    print("h(%g K) = %.6e J/kg" % (T, gas.enthalpy_mass))
