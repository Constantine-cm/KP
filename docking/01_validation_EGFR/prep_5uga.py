rec_lines, lig_lines, coords = [], [], []

with open("5UGA.pdb") as f:
    for line in f:
        rec = line[:6].strip()
        alt = line[16] if len(line) > 16 else " "
        res = line[17:20].strip() if len(line) > 19 else ""
        chain = line[21] if len(line) > 21 else ""

        if rec == "ATOM" and chain == "A" and alt in (" ", "A"):
            rec_lines.append(line[:16] + " " + line[17:])
        elif rec == "HETATM" and res == "8BM" and chain == "A" and alt in (" ", "A"):
            clean_line = line[:16] + " " + line[17:]
            lig_lines.append(clean_line)
            elem = line[76:78].strip()
            if elem != "H":
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))

with open("5UGA_receptor.pdb", "w") as f:
    f.writelines(rec_lines)
with open("8BM_native.pdb", "w") as f:
    f.writelines(lig_lines)

cx = sum(c[0] for c in coords) / len(coords)
cy = sum(c[1] for c in coords) / len(coords)
cz = sum(c[2] for c in coords) / len(coords)
print(f"Atom reseptor : {len(rec_lines)} | Atom 8BM : {len(lig_lines)}")
print(f"Pusat 8BM     : center_x={cx:.3f}, center_y={cy:.3f}, center_z={cz:.3f}")
