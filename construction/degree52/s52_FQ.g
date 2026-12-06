# Families F and Q, and the groups of family T with several two-block systems.
Read("d52lib.g");;
F:=T52Fours(13,OUT);;
grp:=[];;
sis:=Filtered([1..NrPrimitiveGroups(13)],i->not IsSolvableGroup(PrimitiveGroup(13,i))
  and Socle(PrimitiveGroup(13,i))=PrimitiveGroup(13,i));;
for hi in [4,5] do
  Append(grp,T50Affine(13,4,hi,OUT,[2,4,26]));
  for si in sis do Append(grp,T52Simple(13,4,si,hi,OUT,[2,4,26]));od;
od;;
T50Dump(Concatenation(OUT,"/Q_p13_raw.g"),grp,52);
T50Dump(Concatenation(OUT,"/T_multi.g"),T52TwoBlocksMulti(13,OUT),52);
Print("FQ DONE\n");
QUIT;
