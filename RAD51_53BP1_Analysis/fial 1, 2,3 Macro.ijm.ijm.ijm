macro "FULL Pipeline (Ask ALL pairs first + STOP if 1/2/3 not empty) : Step1->Step2->Step3" {

    // ========= Step 2 settings (edit if needed) =========
    rolling = 50;
    lightBackground = false;
    useSliding = true;
    disableSmoothing = true;

    // ========= How many pairs? =========
    nStr = getString("How many INPUT/OUTPUT pairs?", "2");
    n = parseInt(nStr);
    if (n<=0) exit("Invalid number of pairs.");

    // ========= Collect ALL folders first =========
    inDirs   = newArray(n);
    outRoots = newArray(n);

    for (k=0; k<n; k++) {
        idx = k+1;

        inDir = getDirectory("Pair " + idx + ": Choose INPUT folder (original stacks)");
        if (inDir=="") exit("Canceled on pair " + idx);

        outRoot = getDirectory("Pair " + idx + ": Choose OUTPUT ROOT folder (will create 1,2,3)");
        if (outRoot=="") exit("Canceled on pair " + idx);

        inDirs[k]   = inDir;
        outRoots[k] = outRoot;
    }

    // ========= Now RUN all pairs =========
    setBatchMode(true);

    for (k=0; k<n; k++) {
        idx = k+1;

        inDir   = inDirs[k];
        outRoot = outRoots[k];

        sep = File.separator;
        out1 = outRoot + "1" + sep;
        out2 = outRoot + "2" + sep;
        out3 = outRoot + "3" + sep;

        File.makeDirectory(out1);
        File.makeDirectory(out2);
        File.makeDirectory(out3);

        // SAFETY: stop if any output folder already has files (prevents overwrite/mixing)
        assertEmptyOrExit(out1, "Folder 1");
        assertEmptyOrExit(out2, "Folder 2");
        assertEmptyOrExit(out3, "Folder 3");

        print("==================================================");
        print("RUN Pair " + idx);
        print("Input : " + inDir);
        print("Out1  : " + out1);
        print("Out2  : " + out2);
        print("Out3  : " + out3);

        step1_split_and_save(inDir, out1);
        step2_bg_subtract(out1, out2, rolling, lightBackground, useSliding, disableSmoothing);
        step3_zmax_project(out2, out3);
    }

    setBatchMode(false);
    print("ALL PAIRS DONE.");
}


// ================= STEP 1 =================
function step1_split_and_save(inDir, outDir) {

    list = getFileList(inDir);
    if (list.length==0) exit("Step1: Input folder empty.");

    processed = 0;
    skipped = 0;

    for (i=0; i<list.length; i++) {

        name = list[i];
        path = inDir + name;
        if (File.isDirectory(path)) continue;

        low = toLowerCase(name);
        if (!(endsWith(low, ".tif") || endsWith(low, ".tiff"))) continue;

        open(path);
        origTitle = getTitle();

        base = stripExt(name);

        totalPlanes = nSlices;
        if (totalPlanes % 2 != 0) {
            print("Step1 SKIP (odd planes): " + name);
            close("*");
            skipped++;
            continue;
        }

        zSlices = totalPlanes / 2;

        run("Stack to Hyperstack...", "channels=2 slices="+zSlices+" frames=1 display=Grayscale xyctz");

        Stack.setChannel(1); run("Blue");
        Stack.setChannel(2); run("Red");

        run("Split Channels");

        // Expected naming (your working version):
        c1 = "C1-" + origTitle;
        c2 = "C2-" + origTitle;

        if (isOpenWindow(c1)==0 || isOpenWindow(c2)==0) {
            print("Step1 SKIP (cannot find channel windows): " + name);
            // print(getList("image.titles")); // debug if ever needed
            close("*");
            skipped++;
            continue;
        }

        selectWindow(c1);
        saveAs("Tiff", outDir + base + "_DAPI.tif");

        selectWindow(c2);
        saveAs("Tiff", outDir + base + "_TRITC.tif");

        close("*");
        processed++;
    }

    print("Step1 DONE. Processed=" + processed + "  Skipped=" + skipped);
}


// ================= STEP 2 =================
function step2_bg_subtract(inputDir, outputDir, rolling, lightBackground, useSliding, disableSmoothing) {

    list = getFileList(inputDir);
    if (list.length==0) exit("Step2: Input folder empty.");

    for (i=0; i<list.length; i++) {

        name = list[i];
        path = inputDir + name;
        if (File.isDirectory(path)) continue;

        low = toLowerCase(name);
        if (!(endsWith(low, ".tif") || endsWith(low, ".tiff"))) continue;

        open(path);

        opts = "rolling=" + rolling + " stack";
        if (lightBackground)  opts += " light";
        if (useSliding)       opts += " sliding";
        if (disableSmoothing) opts += " disable";

        run("Subtract Background...", opts);

        base = stripExt(name);
        saveAs("Tiff", outputDir + base + "_bgsub.tif");

        close("*");
    }

    print("Step2 DONE. Saved to: " + outputDir);
}


// ================= STEP 3 =================
function step3_zmax_project(inDir, outDir) {

    list = getFileList(inDir);
    if (list.length==0) exit("Step3: Input folder empty.");

    processed = 0;

    for (i=0; i<list.length; i++) {

        name = list[i];
        path = inDir + name;
        if (File.isDirectory(path)) continue;

        low = toLowerCase(name);
        if (!(endsWith(low, ".tif") || endsWith(low, ".tiff"))) continue;

        open(path);

        run("Z Project...", "projection=[Max Intensity]");

        base = stripExt(name);
        saveAs("Tiff", outDir + base + "_Zmax.tif");

        close("*");
        processed++;
    }

    print("Step3 DONE. Files projected: " + processed);
}


// ================= SAFETY HELPERS =================
function folderHasFiles(dirPath) {
    if (!File.exists(dirPath)) return false;
    lst = getFileList(dirPath);
    return (lst.length > 0);
}

function assertEmptyOrExit(dirPath, label) {
    if (folderHasFiles(dirPath)) {
        exit("STOP: Output folder is NOT empty:\n" + label + " = " + dirPath +
             "\n\nChoose a new OutputRoot OR empty this folder first.");
    }
}


// ================= GENERAL HELPERS =================
function stripExt(filename) {
    dot = lastIndexOf(filename, ".");
    if (dot > 0) return substring(filename, 0, dot);
    return filename;
}

function isOpenWindow(wtitle) {
    titles = getList("image.titles");
    for (j=0; j<titles.length; j++) {
        if (titles[j] == wtitle) return 1;
    }
    return 0;
}