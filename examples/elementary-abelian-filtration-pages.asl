// The middle generator gives the relation 6 on E2.
// The top generator then maps to the order-three element 2 modulo 6.
let two = eabZTerm[[],0,2]{};
let six = eabZTerm[[],0,6]{};
eabTwisted Weighted[]{(1,0),(0,0),(0,0)}{(0,1,six),(0,2,two)};
eabTwFiltration F(Weighted){0,1,2};
eabTwPageDims[F,1,0,1,0];
eabTwPageDims[F,2,0,1,0];
eabTwPageDims[F,3,0,1,0];

let one = eabZTerm[[],0,1]{};
let middle = eabTwEmbed[Weighted,0,0,1](one);
let top = eabTwEmbed[Weighted,0,0,2](one);
let middle1 = eabTwPageClass[F,1,1](middle);
let top2 = eabTwPageClass[F,2,2](top);
assert eabTwPageD(middle1) == eabTwPageClass[F,1,0](eabTwEmbed[Weighted,1,0,0](six));
let residue = eabTwPageD(top2);
assert residue == eabTwPageClass[F,2,0](eabTwEmbed[Weighted,1,0,0](two));
assert add(residue,add(residue,residue)) == zero[EAbTwPage(F,2,0,1,0)];
assert add(residue,neg(residue)) == zero[EAbTwPage(F,2,0,1,0)];
let finite = \x : EAbTwPage(F,2,0,1,0) => eabTwPageClass[F,2,0](eabTwPageRep(x));
assert finite(residue) == residue;
assert eabTwPageD(residue) == zero[EAbTwPage(F,2,-2,2,0)];
eabTwPageWitness(top2);

let survivor = eabTwPageRep(eabTwPageGen[F,3,2,0,0,0]);
assert eabTwD(survivor) == zero[EAbTwCochain(Weighted,1,0)];
show survivor;

// Moving the top to numeric level 3 delays the same map to d3.
eabTwFiltration G(Weighted){0,1,3};
let gap2 = eabTwPageClass[G,2,3](top);
assert eabTwPageD(gap2) == zero[EAbTwPage(G,2,1,1,0)];
let gap3 = eabTwPageClass[G,3,3](top);
assert eabTwPageD(gap3) == eabTwPageClass[G,3,0](eabTwEmbed[Weighted,1,0,0](two));
eabTwPageDims[G,2,2,0,0];
eabTwPageWitness(gap3);

// The signed Euler cube has a nonzero d1, d2, and d3 from its top column.
let x = eabEulerZ[[0,1,2]]{1};
let y = eabEulerZ[[0,1,2]]{2};
let z = eabEulerZ[[0,1,2]]{4};
eabTwisted EulerCube[0,1,2]{(0,0),(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(0,7)}{
    (0,1,x),(0,2,y),(2,3,x),(1,3,y),
    (0,4,z),(4,5,x),(1,5,z),(4,6,y),(2,6,z),
    (6,7,x),(5,7,y),(3,7,z)
};
eabTwFiltration Cube(EulerCube){0,1,1,2,1,2,2,3};
eabTwPageDims[Cube,1,2,1,7];
eabTwPageDims[Cube,2,1,1,7];
eabTwPageDims[Cube,3,0,1,7];
let start1 = eabTwPageGen[Cube,1,3,0,7,0];
let start2 = eabTwPageGen[Cube,2,3,0,7,0];
let start3 = eabTwPageGen[Cube,3,3,0,7,0];
let start4 = eabTwPageGen[Cube,4,3,0,7,0];
show eabTwPageD(start1);
show eabTwPageD(start2);
show eabTwPageD(start3);
assert eabTwPageD(eabTwPageD(start1)) == zero[EAbTwPage(Cube,1,1,2,7)];
assert eabTwPageD(start4) == zero[EAbTwPage(Cube,4,-1,1,7)];
show eabTwPageRep(start4);
