# Decides minimal transitivity for the groups that props.g left "open"
# (order above 10^8, no proper transitive subgroup found by the fast tests).
# Reads out/*_<deg>.g as written by props.g, writes CONV_OPEN (default
# open_cases_result.g):
# entries [degree, construction index, minimally transitive?].
LoadPackage("transgrp");;
# Degrees and output file; set them before reading this file for other degrees.
if not IsBound(CONV_DEGREES) then CONV_DEGREES:=[49,50,51];fi;
if not IsBound(CONV_OPEN) then CONV_OPEN:="open_cases_result.g";fi;
OpenWitness:=function(g,n)
local dom,b,B,K,M,p,q;
  dom:=[1..n];
  for b in AllBlocks(g) do
    B:=Orbit(g,Set(b),OnSets);
    K:=Kernel(ActionHomomorphism(g,B,OnSets));
    # K is transitive on every block (if nontrivial there).
    # (a) block size p prime: N_G(Syl_p(K)) is transitive (Frattini argument).
    p:=Length(b);
    if IsPrime(p) then
      M:=Normalizer(g,SylowSubgroup(K,p));
      if Size(M)<Size(g) and IsTransitive(M,dom) then return M;fi;
    fi;
    # (b) K together with Sylow subgroups for the primes dividing
    #     the number of blocks is transitive on the blocks.
    M:=ClosureGroup(K,Concatenation(List(Set(Factors(Length(B))),
        q->GeneratorsOfGroup(SylowSubgroup(g,q)))));
    if Size(M)<Size(g) and IsTransitive(M,dom) then return M;fi;
  od;
  return fail;
end;;
OpenDecide:=function(g,n)
local w,m;
  w:=OpenWitness(g,n);
  if w<>fail then return [false,"witness"];fi;
  m:=CALL_WITH_CATCH(MaximalSubgroupClassReps,[g]);
  if m[1]=false then return [fail,"maxsub failed"];fi;
  return [ForAll(m[2],h->not IsTransitive(h,[1..n])),"maxsub"];
end;;
res:=[];;
for deg in CONV_DEGREES do
  recs:=[];
  for f in Filtered(DirectoryContents("out"),
        x->EndsWith(x,Concatenation("_",String(deg),".g"))) do
    Append(recs,Filtered(ReadAsFunction(Concatenation("out/",f))(),r->r[3]="open"));
  od;
  SortBy(recs,r->r[1]);
  for r in recs do
    g:=Group(List(r[4],PermList)); t:=Runtime();
    d:=OpenDecide(g,deg);
    Print(deg," ",r[1]," size ",r[2][1]," minimal ",d[1]," by ",d[2]," ms=",Runtime()-t,"\n");
    Add(res,[deg,r[1],d[1]]);
  od;
od;
out:=OutputTextFile(CONV_OPEN,false);; SetPrintFormattingStatus(out,false);;
AppendTo(out,"# [degree, construction index, minimally transitive?]\nreturn [\n");;
for x in res do AppendTo(out,x,",\n"); od;; AppendTo(out,"];\n");; CloseStream(out);;
QUIT;
