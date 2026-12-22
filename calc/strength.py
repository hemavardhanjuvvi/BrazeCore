"""Pressure strength checks at design (0.5 MPa) and test (0.75 MPa). Stresses in MPa, lengths in mm."""
P, PT, E = 0.50, 0.75, 69e3
Y3003, Y5052 = 35.0, 65.0      # minimum yield, annealed temper (brazed / welded condition), ASTM B209
rows = []
def add(name, k, lim, note): rows.append((name, k*P, k*PT, lim, lim/(k*PT), note))
add("Coolant fin, tension",            (3.0-0.2)/0.2,              Y3003, "P s / t")
add("Air fin, compression (yield)",    2.5/0.15,                   Y3003, "P p / t")
add("Air fin, compression (buckling)", 2.5/0.15, 4*3.14159**2*E/12*(0.15/9.85)**2, "clamped strip")
add("Parting sheet, bending",          2.35**2/(2*0.8**2),         Y3003, "clamped span between fins")
add("Tank wall, hoop",                 40.5/3,                     Y5052, "P r / t")
add("Tank end cap, bending",           0.44*39**2/3**2,            Y5052, "clamped half disc, 0.44 P a^2/t^2")
add("REJECTED flat tank face, 78 wide",0.5*78**2/3**2,             Y5052, "clamped long panel, 0.5 P b^2/t^2")
if __name__ == "__main__":
    print(f"{'item':36s}{'design':>8s}{'test':>8s}{'limit':>8s}{'SF test':>9s}")
    for n,a,b,l,sf,note in rows: print(f"{n:36s}{a:8.1f}{b:8.1f}{l:8.1f}{sf:9.2f}  {note}")
