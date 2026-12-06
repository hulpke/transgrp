# Family P: pair systems, tops of degree 26 given in TOPS.  usage: TOPS:=[...];; Read("s52_P.g");
Read("d52lib.g");;
for hi in TOPS do
  if not IsExistingFile(Concatenation(OUT,"/binary_n26_h",String(hi),".g")) then
    T52BinaryAff(26,hi,OUT);
  fi;
od;
Print("P DONE\n");
QUIT;
