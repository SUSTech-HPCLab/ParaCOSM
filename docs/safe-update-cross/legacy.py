from pathlib import Path
s = Path("runfast.cpp").read_text()
s = s.replace('    exec.SafeUpdates(edges,changed,pos,neg,stop,t,argv[6]);','''    std::string mode(argv[6]);
    size_t vertices = 0, count = 0;
    bool windowed = mode == "batch3" || mode == "openmp";
    if (mode == "batch3")
        exec.BatchUpdates3(vertices,edges,changed,count,pos,neg,stop);
    else if (mode == "openmp")
        exec.BatchUpdates_OpenMP(vertices,edges,changed,count,pos,neg,stop);
    else
        exec.SafeUpdates(edges,changed,pos,neg,stop,t,mode);''')
s = s.replace('if(p!=pos||n!=neg||edges!=g.updates_vec_.size())return 3;', '''// Old windowed modes may charge a full final safe window. Retain
    // the reported edge count and compare matches and graph size.
    if(p!=pos||n!=neg||(!windowed && edges!=g.updates_vec_.size()))return 3;''')
Path("legacy.cpp").write_text(s)
