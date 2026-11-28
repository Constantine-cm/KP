import math

def extract_mode1_to_pdb(pdbqt_path, out_pdb, resname="LIG"):
    atoms = []
    in_model1 = False
    with open(pdbqt_path) as f:
        for line in f:
            if line.startswith("MODEL 1"):
                in_model1 = True
                continue
            if line.startswith("ENDMDL") and in_model1:
                break
            if in_model1 and line.startswith(("ATOM", "HETATM")):
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                atom_name = line[12:16].strip()
                ad_type = line[77:79].strip()
                elem = "C" if ad_type in ("A", "C") else ("N" if ad_type.startswith("N") else ("O" if ad_type.startswith("O") else ("S" if ad_type.startswith("S") else ("H" if ad_type.startswith("H") else ad_type[0]))))
                pdb_line = f"HETATM{len(atoms)+1:5d} {atom_name:<4s} {resname:>3s} L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}\n"
                atoms.append((atom_name, elem, x, y, z, pdb_line))
    with open(out_pdb, "w") as f:
        for a in atoms:
            f.write(a[5])
    return atoms

def load_receptor(pdb_path):
    rec = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                atom_name = line[12:16].strip()
                resname = line[17:20].strip()
                resno = int(line[22:26])
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                elem = line[76:78].strip() or atom_name[0]
                if elem != "H":
                    rec.append((resno, resname, atom_name, elem, x, y, z, line))
    return rec

def analyze_complex(label, lig_pdbqt, resname, rec_atoms, rec_pdb_path):
    lig_pdb = f"{label}_mode1.pdb"
    complex_pdb = f"COMPLEX_{label}.pdb"
    lig_atoms = extract_mode1_to_pdb(lig_pdbqt, lig_pdb, resname)

    with open(rec_pdb_path) as rf, open(complex_pdb, "w") as cf:
        cf.write(rf.read())
        for a in lig_atoms:
            cf.write(a[5])
        cf.write("END\n")

    contacts = {}
    hbonds = []
    key_pocket = {629, 639, 641, 719, 722}

    for la_name, la_el, lx, ly, lz, _ in lig_atoms:
        if la_el == "H":
            continue
        for resno, rname, ra_name, ra_el, rx, ry, rz, _ in rec_atoms:
            d = math.dist((lx, ly, lz), (rx, ry, rz))
            if d <= 4.0:
                key = (resno, rname)
                if key not in contacts or d < contacts[key]:
                    contacts[key] = d
                if d <= 3.5 and la_el in ("N", "O") and ra_el in ("N", "O"):
                    hbonds.append((resno, rname, ra_name, la_name, d))

    print(f"\n=== {label} (Kompleks tersimpan: {complex_pdb}) ===")
    print("Residu kontak (<= 4.0 A):")
    for (resno, rname), d in sorted(contacts.items()):
        tag = " <-- [KEY GNAT POCKET]" if resno in key_pocket else ""
        print(f"  {rname}{resno:<4d} : jarak minimum {d:.2f} A{tag}")

    print("Kandidat Ikatan Hidrogen (N/O <= 3.5 A):")
    if hbonds:
        for resno, rname, ra_name, la_name, d in sorted(hbonds, key=lambda x: x[4]):
            print(f"  {rname}{resno} ({ra_name}) <--> {resname} ({la_name}) : {d:.2f} A")
    else:
        print("  Tidak ditemukan kandidat H-bond polar langsung <= 3.5 A (didominasi hidrofobik/pi).")

rec = load_receptor("NAT10_clean.pdb")
analyze_complex("NAT10_Remodelin", "NAT10_Remodelin_out.pdbqt", "REM", rec, "NAT10_clean.pdb")
analyze_complex("NAT10_AvicequinoneC", "NAT10_AvicequinoneC_out.pdbqt", "AVC", rec, "NAT10_clean.pdb")
