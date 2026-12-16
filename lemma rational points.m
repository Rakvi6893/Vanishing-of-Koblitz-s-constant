ChangeDirectory("/Users/Jacob/OpenImage-master"); // Change this line as needed.
load "main/FindOpenImage.m";

ChangeDirectory("/Users/Jacob/"); // Change this line as needed.
load "Common.m";

function HasPrimitiveCongObstruction(G)
    m:=#BaseRing(G);
    S:=[];
    for d in Divisors(level eq 1 select 1 else &*PrimeDivisors(m)) do;
        if d eq 1 or d eq m then continue; end if;
        pi:=hom<GL(2,Integers(m))->GL(2,Integers(d))|[GL(2,Integers(d))!GL(2,Integers(m)).i:i in [1..#Generators(GL(2,Integers(m)))]]>;
        Gd:=pi(G); 
        S:= S cat [F1(Gd)];
    end for;
    if F1(G) eq 1 and 1 notin S then return true;
    else return false; end if;
end function;

D:=CremonaDatabase();

pi30:=hom<GL(2,Integers(120))->GL(2,Integers(30))|[GL(2,Integers(30))!GL(2,Integers(120)).i:i in [1..#Generators(GL(2,Integers(120)))]]>;



// testing coarse images

for label in ["50a1","50a2","50a3","50a4"] do;
    E:=EllipticCurve(D, label);
    G:=FindOpenImage(E);
    
    G30:=pi30(G); assert #LowIndexSubgroups(G30,2) eq 8;
   
    S:={g:g in Generators(G30)}; 
    S:=S join {-Identity(GL(2,Integers(30)))};
    G30coarse:=sub<GL(2,Integers(30))|[g:g in S]>;
    level:=#BaseRing(G30coarse);
    for d in Divisors(level eq 1 select 1 else &*PrimeDivisors(level)) do;
        if d eq 1 then continue; end if;
        
    pi:=hom<GL(2,Integers(level))->GL(2,Integers(d))|[GL(2,Integers(d))!GL(2,Integers(level)).i:i in [1..#Generators(GL(2,Integers(level)))]]>;
     Gd:=pi(G30coarse);
     if HasPrimitiveCongObstruction(Gd) eq true then 
         label;
         d;
     end if;
 
 end for;
    
end for;

for label in ["50a1","50a2","50a3","50a4"] do;
 
 E:=EllipticCurve(D, label);


 for d in [1,-2,-3,5,-15,6,-10,30] do;
 
  Ed:=QuadraticTwist(E,d);
  Gd:=FindOpenImage(Ed);
  
  Gd30:=pi30(Gd);
  
 
  level:=#BaseRing(Gd30);
    for divisor in Divisors(m eq 1 select 1 else &*PrimeDivisors(level)) do;
        if divisor eq 1 then continue; end if;
        
    pi:=hom<GL(2,Integers(level))->GL(2,Integers(divisor))|[GL(2,Integers(divisor))!GL(2,Integers(level)).i:i in [1..#Generators(GL(2,Integers(level)))]]>;
     Gd:=pi(Gd30);
     if HasPrimitiveCongObstruction(Gd) eq true then label;CremonaReference(Ed);divisor;d;end if;
 
 end for;
 
  end for;
  print ".........";
 end for;
/* The twists that have primitive congruence obstruction modulo level 15 and 30 are noted below. The twists that have primitive congruence obstruction modulo 6 and 10 are already accounted as points of genus 0 modular curves.
 50a1
450d3
14400dy3
.........
50a2
450d4
14400dy4
.........
50a3
450d1
14400dy1
.........
50a4
450d2
14400dy2
.........*/
 
 
   
 
 
  
 

