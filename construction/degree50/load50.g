# Run from the archive root. No catalogue is needed merely to load a group.
Census50:=ReadAsFunction("output/transitive50/data/transitive_degree50.g")();;
Census50Metadata:=ReadAsFunction("output/transitive50/data/metadata_degree50.g")();;
Census50Group:=function(i)
  return Group(List(Census50[i],PermList));
end;;
Print("Loaded ",Length(Census50)," degree-50 representatives. Use Census50Group(i).\n");
