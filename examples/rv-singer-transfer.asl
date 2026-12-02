assert rvSingerCobar[[12],1,0] == cword{[2]};
assert rvSingerCobar[[12],3,0] == cword{[4]};
assert rvSingerCobar[[12],7,0] == cword{[8]};
assert rvSingerCobar[[2,7],2,0] == cword{[2],[2]};

let c0 = rvSingerCobar[[1,5,8],8,0];
let expected = add(
    add(cword{[0,0,1],[2],[2]}, cword{[0,2],[0,1],[2]}),
    add(
        add(cword{[0,2],[3],[2]}, cword{[4],[2,1],[2]}),
        add(cword{[4],[4],[0,1]}, cword{[4],[4],[3]})
    )
);
assert c0 == expected;
assert cobarD(c0) == zero[Cobar(4,11)];
assert rvSingerExt[[1,5,8],8,0] == extClass(c0);
assert extClass(c0) == extgen[3,11,0];

rvSingerData[[12],7];
rvSingerData[[2,7],1];
rvSingerData[[2,7],2];
rvSingerData[[1,5,8],8];
show extClass(c0);
