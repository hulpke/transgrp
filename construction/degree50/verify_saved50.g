Read("output/transitive50/common.g");;
(function()
local images,meta,counts,totals,i,g,row,bs,fam,blocks,act,k,localg,n,p,h,start;
start:=Runtime();images:=ReadAsFunction("output/transitive50/data/transitive_degree50.g")();
meta:=ReadAsFunction("output/transitive50/data/metadata_degree50.g")();counts:=ReadAsFunction("output/transitive50/data/counts_degree50.g")();
Assert(1,Length(images)=Length(meta));totals:=List(counts,x->[x[1],0]);
for i in [1..Length(images)] do
 g:=Group(List(images[i],PermList));row:=meta[i];fam:=row[1];bs:=AllBlocks(g);
 Assert(1,IsTransitive(g,[1..50]) and Size(g)=row[4] and SortedList(List(bs,Length))=row[5]);
 totals[Position(List(totals,x->x[1]),fam)][2]:=totals[Position(List(totals,x->x[1]),fam)][2]+1;
 if fam="primitive" then Assert(1,IsPrimitive(g) and Length(bs)=0 and g=PrimitiveGroup(50,row[2]));
 else
  if fam="binary" then n:=25;p:=2;
   Assert(1,ForAny(bs,b->Length(b)=2));
  elif fam="two25" then n:=2;p:=25;
   Assert(1,not ForAny(bs,b->Length(b)=2) and Number(bs,b->Length(b)=25)=1);
  elif fam in ["affine5","simple5"] then n:=10;p:=5;
   Assert(1,not ForAny(bs,b->Length(b) in [2,25]) and Number(bs,b->Length(b)=5)=1);
  else n:=5;p:=10;
   Assert(1,not ForAny(bs,b->Length(b) in [2,5,25]) and Number(bs,b->Length(b)=10)=1);
  fi;
  blocks:=List([0..n-1],j->[p*j+1..p*j+p]);act:=ActionHomomorphism(g,blocks,OnSets);k:=Kernel(act);
  Assert(1,Size(g)=Size(k)*Size(Image(act)));
  if fam="two25" then
   Assert(1,Image(act)=SymmetricGroup(2) and Action(k,[1..25])=TransitiveGroup(25,row[2]));
  else Assert(1,Image(act)=TransitiveGroup(n,row[2]));fi;
  if fam="binary" then Assert(1,IsElementaryAbelian(k) or Size(k)=1);
  elif fam="affine5" then
   localg:=Action(k,[1..5]);Assert(1,Size(localg) in [5,10,20]);
  elif fam="simple5" then
   localg:=Action(k,[1..5]);Assert(1,Size(localg) in [60,120]);
  elif fam="simple10" then
   localg:=Action(Stabilizer(g,[1..10],OnSets),[1..10]);Assert(1,IsPrimitive(localg));
  fi;
 fi;
 if i mod 500=0 then Print("VERIFIED saved representatives ",i,"/",Length(images),"\n");fi;
od;
Assert(1,totals=counts and Length(images)=Sum(counts,x->x[2]));
Print("VERIFIED SAVED degree50 ",Length(images)," counts=",counts," ms=",Runtime()-start,"\n");
PrintTo("output/transitive50/data/saved_verification.g","return ",[Length(images),counts,Runtime()-start],";\n");
end)();QUIT;
