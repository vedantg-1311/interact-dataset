reinitialize
load PATH/TO/YOUR/STRUCTURE.cif, complex
hide everything
show cartoon, complex
color gray70, complex
color marine, chain H
color orange, chain L
set stick_radius, 0.18
select ifaceA, (chain H and (resi 44+45+47+50+58+91+100+101+102+103+104+105+122+123+124+125+126+137+141+143+164+166+167+169+171+178+179+180+208+213+214))
select ifaceB, (chain L and (resi 36+38+41+42+43+44+46+49+55+87+89+91+92+94+95+96+98+100+116+118+121+122+123+124+127+131+133+135+137+138+160+162+163+164+174+175+176+180+213+214))
show sticks, ifaceA or ifaceB
util.cnc
zoom ifaceA or ifaceB, 10
distance d1, (chain H and resi 91 and name OH), (chain L and resi 38 and name NE2)
distance d2, (chain H and resi 100 and name N), (chain L and resi 36 and name OH)
distance d3, (chain H and resi 208 and name NZ), (chain L and resi 123 and name OE1)
distance d4, (chain H and resi 102 and name OH), (chain L and resi 55 and name OH)
distance d5, (chain H and resi 100 and name O), (chain L and resi 36 and name CE1)
distance d6, (chain H and resi 103 and name O), (chain L and resi 43 and name OG)
distance d7, (chain H and resi 167 and name O), (chain L and resi 162 and name OG)
distance d8, (chain H and resi 100 and name O), (chain L and resi 89 and name NE2)
distance d9, (chain H and resi 103 and name O), (chain L and resi 43 and name CB)
distance d10, (chain H and resi 100 and name CB), (chain L and resi 36 and name OH)
distance d11, (chain H and resi 164 and name NE2), (chain L and resi 138 and name OD1)
distance d12, (chain H and resi 214 and name OD2), (chain L and resi 214 and name CB)
distance d13, (chain H and resi 100 and name NH2), (chain L and resi 92 and name O)
distance d14, (chain H and resi 91 and name CZ), (chain L and resi 38 and name NE2)
distance d15, (chain H and resi 104 and name C), (chain L and resi 43 and name OG)
distance d16, (chain H and resi 100 and name CA), (chain L and resi 36 and name OH)
distance d17, (chain H and resi 104 and name O), (chain L and resi 43 and name CA)
distance d18, (chain H and resi 105 and name N), (chain L and resi 43 and name OG)
distance d19, (chain H and resi 214 and name OD2), (chain L and resi 214 and name OXT)
distance d20, (chain H and resi 122 and name CE1), (chain L and resi 124 and name CA)
distance d21, (chain H and resi 180 and name OG), (chain L and resi 137 and name OD1)
distance d22, (chain H and resi 103 and name NE1), (chain L and resi 36 and name CE1)
distance d23, (chain H and resi 137 and name O), (chain L and resi 118 and name CZ)
distance d24, (chain H and resi 164 and name CE1), (chain L and resi 174 and name OG)
distance d25, (chain H and resi 100 and name CE2), (chain L and resi 98 and name CZ)
distance d26, (chain H and resi 103 and name NE1), (chain L and resi 36 and name CD1)
distance d27, (chain H and resi 103 and name CB), (chain L and resi 44 and name O)
distance d28, (chain H and resi 214 and name OD2), (chain L and resi 214 and name C)
distance d29, (chain H and resi 208 and name NZ), (chain L and resi 123 and name CD)
distance d30, (chain H and resi 100 and name O), (chain L and resi 89 and name OE1)
distance d31, (chain H and resi 208 and name NZ), (chain L and resi 123 and name OE2)
distance d32, (chain H and resi 45 and name CD1), (chain L and resi 87 and name CE2)
distance d33, (chain H and resi 58 and name OE1), (chain L and resi 94 and name CE2)
distance d34, (chain H and resi 104 and name O), (chain L and resi 43 and name OG)
distance d35, (chain H and resi 47 and name CB), (chain L and resi 96 and name O)
distance d36, (chain H and resi 104 and name O), (chain L and resi 43 and name CB)
distance d37, (chain H and resi 91 and name CE1), (chain L and resi 38 and name NE2)
distance d38, (chain H and resi 103 and name CE3), (chain L and resi 44 and name CG)
distance d39, (chain H and resi 164 and name ND1), (chain L and resi 174 and name OG)
distance d40, (chain H and resi 103 and name CD2), (chain L and resi 44 and name CB)
distance d41, (chain H and resi 102 and name CZ), (chain L and resi 55 and name OH)
distance d42, (chain H and resi 164 and name CE1), (chain L and resi 138 and name ND2)
distance d43, (chain H and resi 166 and name CE1), (chain L and resi 175 and name N)
distance d44, (chain H and resi 171 and name NE2), (chain L and resi 180 and name OG1)
distance d45, (chain H and resi 103 and name CB), (chain L and resi 44 and name CD)
distance d46, (chain H and resi 167 and name CG), (chain L and resi 163 and name O)
distance d47, (chain H and resi 137 and name O), (chain L and resi 118 and name CE2)
distance d48, (chain H and resi 122 and name CE1), (chain L and resi 124 and name N)
distance d49, (chain H and resi 122 and name CB), (chain L and resi 121 and name OG)
distance d50, (chain H and resi 100 and name CB), (chain L and resi 36 and name CZ)
hide labels, all
