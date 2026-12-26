"""The MOSE gas of test/coupled-307-n2stag as a Cantera yaml for ATLAS GPB (phase = n2stag-gas):
N2 CO C2H2 H2 CH4 H2O CO2 C2H4 C6H6 H C10H8, NASA polynomials of Cantera's nasa_gas.yaml (7 coefficients, 200-1000-6000 K,
the formation datum of FUSS's tables), and the Lennard-Jones transport records of one published file for all eleven: USC
Mech II's trandat.txt (the authors' copy,
https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/USC%20Mech%20II/trandat.txt, Last-Modified
2013-10-23 08:39:32 GMT, sha256 35c110cd2275845c4f4e4d57325cb59e4065ac7403b641cbd1cb7a3e1f6ca783; README.md), copied below
verbatim (trailing blanks dropped) with their line numbers. gri30.yaml's records of the nine species it has are the same
numbers. H2O CO2 C2H4 C6H6 H and C10H8 are the species the equilibrium calculation needs on top of the first five to follow
FUSS's TACOT gas (README.md).
    python3 make_gas_yaml.py [OUT.yaml [TRANDAT]]
With TRANDAT (the downloaded trandat.txt), the file's sha256 and the eleven lines are checked first.
GPB's species route cannot build this gas (README.md): its default database nasa9.yaml names acetylene
`C2H2,acetylene`, so `species = N2 CO C2H2 H2 CH4` writes N2 CO H2 CH4 without a word (exit 0), and with the database's
name Cantera stops GPB (`Missing gas-phase transport data`: ATLAS's Lennard-Jones.yaml has no C2H2). A comma-separated
species list keeps only its last name, silently as well."""
import hashlib
import sys
import cantera as ct

KEEP = [("N2", "N2"), ("CO", "CO"), ("C2H2", "C2H2,acetylene"), ("H2", "H2"), ("CH4", "CH4"),
        ("H2O", "H2O"), ("CO2", "CO2"), ("C2H4", "C2H4"), ("C6H6", "C6H6"), ("H", "H"), ("C10H8", "C10H8,naphthale")]
TRANDAT_SHA256 = "35c110cd2275845c4f4e4d57325cb59e4065ac7403b641cbd1cb7a3e1f6ca783"
# trandat.txt (CRLF line ends): line number, the record. Columns: name, geometry (0 atom, 1 linear, 2 nonlinear),
# eps/k [K], sigma [A], dipole [D], polarizability [A^3], Z_rot; "!" starts a comment
USC = {"N2":    (88,  "N2                 1    97.530     3.621     0.000     1.760     4.000"),
       "CO":    (9,   "CO                 1    98.100     3.650     0.000     1.950     1.800"),
       "C2H2":  (20,  "C2H2               1   209.000     4.100     0.000     0.000     2.500"),
       "H2":    (84,  "H2                 1    38.000     2.920     0.000     0.790   280.000"),
       "CH4":   (8,   "CH4                2   141.400     3.746     0.000     2.600    13.000"),
       "H2O":   (85,  "H2O                2   572.400     2.605     1.844     0.000     4.000"),
       "CO2":   (10,  "CO2                1   244.000     3.763     0.000     2.650     2.100"),
       "C2H4":  (23,  "C2H4               2   280.800     3.971     0.000     0.000     1.500"),
       "C6H6":  (100, "C6H6               2   464.8       5.29      0.00     10.32      0.000  !  benze"),
       "H":     (83,  "H                  0   145.000     2.050     0.000     0.000     0.000"),
       "C10H8": (162, "C10H8              2   630.4       6.18      0.00     16.50      1.000  !  napht")}
GEOMETRY = {"0": "atom", "1": "linear", "2": "nonlinear"}

if len(sys.argv) > 2:
    raw = open(sys.argv[2], "rb").read()
    if hashlib.sha256(raw).hexdigest() != TRANDAT_SHA256:
        sys.exit("%s: sha256 %s, not the published file's" % (sys.argv[2], hashlib.sha256(raw).hexdigest()))
    lines = raw.decode("ascii").split("\r\n")
    for name, (n, rec) in USC.items():
        if lines[n - 1].rstrip() != rec:
            sys.exit("%s line %d is %r, not %s's record" % (sys.argv[2], n, lines[n - 1], name))
    print("%s: sha256 and the %d records PASS" % (sys.argv[2], len(USC)))
nasa = {s.name: s for s in ct.Species.list_from_file("nasa_gas.yaml")}
species = []
for name, nasa_name in KEEP:
    src = nasa[nasa_name]
    sp = ct.Species(name, src.composition, charge=src.charge)
    sp.thermo = src.thermo
    t = USC[name][1].split("!")[0].split()
    assert t[0] == name, "the record of %s names %s" % (name, t[0])
    eps, sigma, mu, alpha, zrot = (float(v) for v in t[2:])
    sp.transport = ct.GasTransportData()
    sp.transport.set_customary_units(GEOMETRY[t[1]], sigma, eps, mu, alpha, zrot)
    species.append(sp)
gas = ct.Solution(thermo="ideal-gas", species=species, kinetics="none", transport_model="mixture-averaged",
                  name="n2stag-gas")
gas.write_yaml(sys.argv[1] if len(sys.argv) > 1 else "n2stag-gas.yaml")
for s in species:
    print("%-5s NASA %g..%g K, h(298.15) %.6e J/kmol" % (s.name, s.thermo.min_temp, s.thermo.max_temp, s.thermo.h(298.15)))
