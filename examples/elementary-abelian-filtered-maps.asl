// The two differentials lower filtration by three and four.
let one = eabZTerm[[],0,1]{};
let six = eabZTerm[[],0,6]{};
eabTwisted X[]{(1,0),(0,0),(1,0),(0,0)}{(0,1,six),(2,3,one)};
eabTwFiltration F(X){0,3,1,5};
let id = eabTwHomId[X];
let keepK = add(eabTwHomEntry[X,X,0,0,0,0](one),eabTwHomEntry[X,X,0,0,1,1](one));
let w = eabTwHomEntry[X,X,-1,0,3,2](one);
assert eabTwHomD(w) == add(id,neg(keepK));
let d = eabTwPageGen[F,4,1,1,0,0];
assert eabTwPageMap[F,F,0](id,d) == d;
assert eabTwPageMap[F,F,0](keepK,d) == zero[EAbTwPage(F,4,1,1,0)];
let rawD = eabTwEmbed[X,1,0,2](one);
assert eabTwPageClass[F,5,1](rawD) == zero[EAbTwPage(F,5,1,1,0)];
eabTwPageHomotopy[F,F,0,5,1](id,keepK,w,rawD);
// A shifted query also exercises the nonzero lower relation and a formal
// degree-minus-one upper antecedent.
let rawC = eabTwEmbed[X,0,0,3](one);
eabTwPageHomotopy[F,F,1,4,5](id,keepK,w,rawC);
// For an odd map the same lower term enters with the opposite sign.
let wOdd = eabTwHomEntry[X,X,0,0,2,2](one);
let oddBoundary = eabTwHomD(wOdd);
eabTwPageHomotopy[F,F,0,4,5](oddBoundary,zero[EAbTwHom(X,X,1,0)],wOdd,rawC);

let a = eabTwPageGen[F,3,3,0,0,0];
assert eabTwPageD(a) == eabTwPageClass[F,3,0](eabTwEmbed[X,1,0,0](six));
eabTwPageDims[F,4,0,1,0];
let idOnTorsion = \x : EAbTwPage(F,4,0,1,0) => eabTwPageMap[F,F,0](id,x);
let five = eabTwPageClass[F,4,0](eabTwEmbed[X,1,0,0](eabZTerm[[],0,5]{}));
assert idOnTorsion(five) == five;
show five;

// This odd-degree morphism has opposite nonzero raw differential images.
eabTwisted K[]{(1,0),(0,0)}{(0,1,six)};
eabTwisted L[]{(2,0),(1,0)}{(0,1,six)};
eabTwFiltration Source(K){0,3};
eabTwFiltration Target(L){2,5};
let odd = add(eabTwHomEntry[K,L,1,0,0,0](neg(one)),eabTwHomEntry[K,L,1,0,1,1](one));
let generator = eabTwPageGen[Source,3,3,0,0,0];
let image = eabTwPageMap[Source,Target,2](odd,generator);
assert eabTwPageD(image) == neg(eabTwPageMap[Source,Target,2](odd,eabTwPageD(generator)));
eabTwPageMapWitness[Source,Target,2](odd,generator);

// A genuinely negative filtration shift transports the character as well.
eabTwisted Base[4]{(0,0)}{};
eabTwisted Signed[4]{(0,1)}{};
eabTwFiltration High(Base){4};
eabTwFiltration Low(Signed){1};
let chi = eabTwHomEntry[Base,Signed,0,1,0,0](eabZTerm[[4],0,1]{0});
assert eabTwPageMap[High,Low,-3](chi,eabTwPageGen[High,1,4,0,0,0])
    == eabTwPageGen[Low,1,1,0,1,0];
