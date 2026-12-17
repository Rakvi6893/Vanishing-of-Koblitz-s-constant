ChangeDirectory("/Users/Jacob/OpenImage-master"); // Change this line as needed.
load "main/FindOpenImage.m";

ChangeDirectory("/Users/Jacob/"); // Change this line as needed.
load "Common.m";

ChangeDirectory("/Users/Jacob/"); // Change this line as needed.
load "PrimObs.m";

gps:=[<"6.24.0-3.a.1.1",6,[[1, 0, 3, 5], [2, 3, 3, 2]]>,<"6.8.0-3.a.1.1",6,[[2, 5, 3, 4], [5, 1, 0, 5]]>,<"6.8.0-3.a.1.2",6,[[4, 3, 3, 2], [5, 5, 3, 4]]>,<"10.120.0-5.a.1.1",10,[[1, 3, 5, 2], [9, 9, 0, 7]]>,<"10.24.0-5.a.2.2",10,[[3, 8, 3, 5], [4, 7, 5, 8]]>,<"10.24.0-5.a.1.1",10,[[1, 9, 0, 9], [8, 3, 7, 8]]>,<"14.48.0-7.a.1.1",14,[[11, 9, 8, 5], [12, 1, 1, 12]]>,<"14.48.0-7.a.2.1",14,[[6, 3, 7, 2], [13, 11, 5, 12]]>];

D:=CremonaDatabase();
for label in ["450d4","450d3","450d1","450d2","14400dy4","14400dy3","14400dy1","14400dy2"] do;
label;
E:=EllipticCurve(D, label);
G:=FindOpenImage(E);
level:=#BaseRing(G);
for group in gps do;
    
    gp:=sub<GL(2,Integers(group[2]))|group[3]>;
    pi1:=hom<GL(2,Integers(level*7))->GL(2,Integers(level))|[GL(2,Integers(level))!GL(2,Integers(level*7)).i:i in [1..#Generators(GL(2,Integers(level*7)))]]>;
pi:=hom<GL(2,Integers(level*7))->GL(2,Integers(group[2]))|[GL(2,Integers(group[2]))!GL(2,Integers(level*7)).i:i in [1..#Generators(GL(2,Integers(level*7)))]]>;
 Gd:=pi(G@@pi1);
 if IsConjugate(GL(2,Integers(group[2])),Gd,gp) eq true then;group[1];end if;
 
 end for;
 print ".........";
 end for;
 
// curves that have primitive mod 15 or mod 30 obstruction do not admit primitive obstruction modulo any other level


// Table 5. Generators for the groups corresponding to the covered curves
// are taken from the LMFDB.

targets:=[
    <"15.72.3.a.1",15,[[7,5,0,2],[8,1,0,1],[8,10,0,7],[11,7,0,4]]>,
    <"21.96.5.a.1",21,[[1,17,0,2],[2,9,0,8],[19,17,0,20],[20,4,0,1]]>,
    <"15.240.9.a.1",15,[[1,5,0,11],[1,9,0,7],[11,4,0,2],[14,10,0,4]]>,
    <"21.96.3.a.1",21,[[1,0,0,5],[8,15,0,5],[13,12,0,20],[13,20,0,19]]>,
    <"21.96.3.a.2",21,[[11,15,0,8],[16,14,0,13],[17,14,0,1],[20,12,0,20]]>,
    <"35.144.7.a.2",35,[[8,31,0,23],[13,18,0,24],[27,21,0,8],[34,8,0,31]]>,
    <"35.144.7.a.1",35,[[4,1,0,8],[26,25,0,22],[27,17,0,1],[34,9,0,34]]>
];

// In the order of Table 5, <i,j,k,C> gives the pair gps[i], gps[j],
// the covered curve targets[k] and a conjugating matrix C.

pairs:=[
    <1,4,1,[6,10,10,1]>, <1,5,1,[6,10,7,1]>, <1,6,1,[6,10,7,1]>,
    <1,7,2,[15,7,1,1]>, <1,8,2,[15,7,1,1]>,
    <2,4,3,[1,0,0,13]>, <2,7,4,[1,0,15,1]>, <2,8,5,[1,0,15,1]>,
    <3,4,3,[1,0,0,13]>, <3,7,4,[1,0,15,1]>, <3,8,5,[1,0,15,1]>,
    <4,7,6,[1,0,15,1]>, <4,8,7,[1,0,15,1]>,
    <5,7,6,[1,0,22,1]>, <5,8,7,[1,0,22,1]>,
    <6,7,6,[1,0,22,1]>, <6,8,7,[1,0,22,1]>
];

// The reduction of the fiber product modulo pq is contained in
// the product of the mod p and mod q images. We check containment
// for this product and -I after conjugating by C.

assert #pairs eq 17;
for tuple in pairs do;
    gp:=gps[tuple[1]];
    gq:=gps[tuple[2]];
    target:=targets[tuple[3]];
    p:=gp[2] div 2;
    q:=gq[2] div 2;
    assert p*q eq target[2];

    A:=GL(2,Integers(p*q));
    H:=sub<A|target[3]>;
    C:=A!(tuple[4]);
    I:=[1,0,0,1];
    assert -Identity(A) in H;
    for g in gp[3] do;
        h:=A![CRT([g[i],I[i]],[p,q]):i in [1..4]];
        assert (C^-1*h*C) in H;
    end for;
    for g in gq[3] do;
        h:=A![CRT([I[i],g[i]],[p,q]):i in [1..4]];
        assert (C^-1*h*C) in H;
    end for;
    <gp[1],gq[1],target[1]>;
end for;


gp1:=sub<GL(2,Integers(6))|[[2, 5, 3, 4], [5, 1, 0, 5]]>;//"6.8.0-3.a.1.1"

gp2:=sub<GL(2,Integers(6))|[[4, 3, 3, 2], [5, 5, 3, 4]]>;//"6.8.0-3.a.1.2"

gp3:= sub<GL(2,Integers(10))|[[3, 8, 3, 5], [4, 7, 5, 8]]>;//"10.24.0-5.a.2.2"

gp4:=sub<GL(2,Integers(10))|[[1, 9, 0, 9], [8, 3, 7, 8]]>;//"10.24.0-5.a.1.1"

pi6:=hom<GL(2,Integers(120))->GL(2,Integers(6))|[GL(2,Integers(6))!GL(2,Integers(120)).i:i in [1..#Generators(GL(2,Integers(120)))]]>;
pi10:=hom<GL(2,Integers(120))->GL(2,Integers(10))|[GL(2,Integers(10))!GL(2,Integers(120)).i:i in [1..#Generators(GL(2,Integers(120)))]]>;

D:=CremonaDatabase();
for label in ["50a1","50a2","50a3","50a4"] do;
label;
E:=EllipticCurve(D, label);
G:=FindOpenImage(E);
G6:=pi6(G);
 assert -Identity(GL(2,Integers(6))) in G6 eq false;
 assert IsConjugate(GL(2,Integers(6)),G6,gp1) eq false;
 assert IsConjugate(GL(2,Integers(6)),G6,gp2) eq false;
 assert #LowIndexSubgroups(G6,2) eq 4;
 for d in [1,-2,-3,6] do;
 Ed:=QuadraticTwist(E,d);
 Gd:=FindOpenImage(Ed);
 Gd6:=pi6(Gd);
 if IsConjugate(GL(2,Integers(6)),Gd6,gp1) eq true or IsConjugate(GL(2,Integers(6)),Gd6,gp2) eq true then
 d;
 IsConjugate(GL(2,Integers(10)),pi10(Gd),gp3);
 IsConjugate(GL(2,Integers(10)),pi10(Gd),gp4);
 
 end if;
 end for;
 print ".........";
 end for;
 
/*50a1
-2
false
false
6
false
false
.........
50a2
-2
false
false
6
false
false
.........
50a3
-2
false
false
6
false
false
.........
50a4
-2
false
false
6
false
false
.........*/


D:=CremonaDatabase();
for tuple in [<"50b1",120,6>,<"50a1",120,10>,<"450b1",120,10>,<"162c1",504,14>,<"162b1",504,14>] do;
    
    E:=EllipticCurve(D, tuple[1]);
    G:=FindOpenImage(E);
    pid:=hom<GL(2,Integers(tuple[2]))->GL(2,Integers(tuple[3]))|[GL(2,Integers(tuple[3]))!GL(2,Integers(tuple[2])).i:i in [1..#Generators(GL(2,Integers(tuple[2])))]]>;
    Gd:=pid(G);
  
    assert F1(Gd) lt 1;
    
end for;



// Examples realizing the primitive obstruction sets in Theorem 4.
// The possible levels in PrimObs follow from Theorem 3 and Proposition 10.

for tuple in [*
    <[0,0,1,-1,0],{}>,
    <[0,1,0,1,0],{2}>,
    <[2,0,1,0,0],{3}>,
    <[0,-1,-1,0,0],{5}>,
    <[0,0,0,4500,1170000],{6}>,
    <[-1,-4,-4,0,0],{7}>,
    <[0,-1,1,-1250,31239],{10}>,
    <[0,0,0,-588,12656],{14}>,
    <[1,-1,0,198,436],{15}>,
    <[0,0,0,12660,-248560],{30}>,
    <[0,-2,-2,0,0],{2,3}>,
    <[1,0,0,-45,81],{2,5}>
*] do;
    E:=EllipticCurve(tuple[1]);
    assert Denominator(jInvariant(E)) gt 1;
    assert PrimObs(E) eq tuple[2];
end for;
