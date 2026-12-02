// Separate square-zero parameters on K(6+s) and K(9+t).
eabTwisted Six[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,6]{})};
eabTwisted Nine[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,9]{})};
eabTwExternal Underlying(Six,Nine);
eabTwMonomialBase Line{0}{{1}};
eabTwMonomialBase Square{0,0}{{1,1}};
let a = eabTwMultiDef[Six,Line]{({1},eabTwHomEntry[Six,Six,1,0,0,1](eabZTerm[[],0,1]{}))};
let b = eabTwMultiDef[Nine,Line]{({1},eabTwHomEntry[Nine,Nine,1,0,0,1](eabZTerm[[],0,1]{}))};
let external = eabTwMultiExternal[Underlying,Square](a,b);
assert eabTwMultiCoeff{1,1}(external) == zero[EAbTwHom(Underlying,Underlying,1,0)];
eabTwMultiModel Grid(external);
eabTwMultiModel RealSix(a);
eabTwMultiModel RealNine(b);
eabTwExternal Product(RealSix,RealNine);
let iso = eabTwMultiExternalIso[Grid,Product];
let inverse = eabTwMultiExternalInverse[Grid,Product];
assert eabTwHomCompose(iso,inverse) == eabTwHomId[Grid];
assert eabTwHomCompose(inverse,iso) == eabTwHomId[Product];

let t = eabTwBaseVar[Line,0];
let diagonal = eabTwBaseMap[Square,Line](t,t);
eabTwMultiModel Diagonal(eabTwMultiBaseChange(diagonal,external));
let induced = eabTwMultiBaseMap[Grid,Diagonal](diagonal);
assert eabTwHomD(induced) == zero[EAbTwHom(Grid,Diagonal,1,0)];
eabTwDims[Grid,1,0];
eabTwDims[Grid,2,0];
eabTwDims[Diagonal,1,0];
eabTwDims[Diagonal,2,0];

// The ordered middle pair is (left degree one, right degree one).
// z=(36-4t,54-9s) maps to twice c=(-2t,-3t) modulo D(6-t).
let z = add(add(eabTwEmbed[Grid,1,0,13](eabZTerm[[],0,36]{}),
                 eabTwEmbed[Grid,1,0,9](eabZTerm[[],0,-4]{})),
            add(eabTwEmbed[Grid,1,0,14](eabZTerm[[],0,54]{}),
                 eabTwEmbed[Grid,1,0,6](eabZTerm[[],0,-9]{})));
let c = add(eabTwEmbed[Diagonal,1,0,1](eabZTerm[[],0,-2]{}),
            eabTwEmbed[Diagonal,1,0,2](eabZTerm[[],0,-3]{}));
let lift = add(eabTwEmbed[Diagonal,0,0,7](eabZTerm[[],0,6]{}),
               eabTwEmbed[Diagonal,0,0,3](eabZTerm[[],0,-1]{}));
let image = eabTwHomAct(induced,z);
assert eabTwD(z) == zero[EAbTwCochain(Grid,2,0)];
assert eabTwHomAct(inverse,eabTwHomAct(iso,z)) == z;
assert image == add(add(c,c),eabTwD(lift));
let zClass = eabTwClass(z);
let threeZ = add(zClass,add(zClass,zClass));
show threeZ;
assert add(threeZ,add(threeZ,threeZ)) == zero[EAbTwH(Grid,1,0)];
let cClass = eabTwClass(c);
show cClass;
assert eabTwExtAct(eabTwExtClass(induced),zClass) == add(cClass,cClass);
show eabTwClass(image);

// For K(2+s) and K(2+t), the Tor generator specializes to D(1-t).
eabTwisted Two[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,2]{})};
eabTwExternal UnderlyingTwo(Two,Two);
let two = eabTwMultiDef[Two,Line]{({1},eabTwHomEntry[Two,Two,1,0,0,1](eabZTerm[[],0,1]{}))};
let externalTwo = eabTwMultiExternal[UnderlyingTwo,Square](two,two);
eabTwMultiModel GridTwo(externalTwo);
eabTwMultiModel DiagonalTwo(eabTwMultiBaseChange(diagonal,externalTwo));
let inducedTwo = eabTwMultiBaseMap[GridTwo,DiagonalTwo](diagonal);
eabTwDims[GridTwo,1,0];
eabTwDims[GridTwo,2,0];
eabTwDims[DiagonalTwo,1,0];
eabTwDims[DiagonalTwo,2,0];
let tor = add(add(eabTwEmbed[GridTwo,1,0,13](eabZTerm[[],0,2]{}),
                   eabTwEmbed[GridTwo,1,0,9](eabZTerm[[],0,-1]{})),
              add(eabTwEmbed[GridTwo,1,0,14](eabZTerm[[],0,2]{}),
                   eabTwEmbed[GridTwo,1,0,6](eabZTerm[[],0,-1]{})));
let oneMinusT = add(eabTwEmbed[DiagonalTwo,0,0,7](eabZTerm[[],0,1]{}),
                    eabTwEmbed[DiagonalTwo,0,0,3](eabZTerm[[],0,-1]{}));
let torClass = eabTwClass(tor);
show add(torClass,torClass);
assert eabTwHomAct(inducedTwo,tor) == eabTwD(oneMinusT);
assert eabTwExtAct(eabTwExtClass(inducedTwo),torClass) == zero[EAbTwH(DiagonalTwo,1,0)];
let top = eabTwEmbed[GridTwo,2,0,12](eabZTerm[[],0,1]{});
let topImage = eabTwHomAct(inducedTwo,top);
assert topImage == eabTwEmbed[DiagonalTwo,2,0,4](eabZTerm[[],0,1]{});
show add(eabTwClass(topImage),eabTwClass(topImage));
show oneMinusT;
