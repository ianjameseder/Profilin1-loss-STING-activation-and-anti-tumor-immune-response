/* ===========================================================================
 *  CD3 / H-DAB  PER-FIELD  batch quantification
 *  (individual unstitched Cytation / Gen5 tiles, colour-camera R/G/B reads)
 *  ImageJ 1.x macro -- run in Fiji (Script Editor, Language = "IJ1 Macro")
 *
 *  Derived from HDAB_TUNEL_batch.ijm, with these changes:
 *    - works on individual FIELDS (tiles) instead of stitched whole slides
 *    - reports OBJECT COUNTS (nuclei / CD3+ cells) as well as areas
 *    - per-field background normalisation, so one fixed threshold is valid
 *      across hundreds of tiles with different vignetting / illumination
 *    - per-field QC metrics (focus, background, tissue fraction) so blank,
 *      out-of-focus and outlier fields can be dropped downstream in R
 *    - one row per field, keeping A1 / B1 (and ROI) separate via columns
 *    - SHAPE FILTERING: a min and a max circularity for both channels
 *
 *  ---------------------------------------------------------------------
 *  BATCH OVER ONE FOLDER PER SLIDE PAIR
 *  ---------------------------------------------------------------------
 *  In BATCH mode you pick the PARENT folder, the one holding
 *
 *      Con-Con-1-Con-Con-2 /  KO-SN011-1-KO-SN011-2 /  ...
 *
 *  and every subfolder is quantified on its own, with its results written
 *  inside it (by default into an "Analysis" subfolder of it). That is what
 *  the R script wants: it reads the design off the folder its CSV sits in,
 *  so one CSV per design folder makes one run_id per slide pair with no
 *  further configuration.
 *
 *  The raw acquisition folders (261118_095608_2026-11-18-CD3-...) hold the
 *  same images again, so a run over both would count every field twice.
 *  Dialog 0 skips any folder whose name starts with a 6-digit date and a
 *  6-digit time, plus anything matching the skip list, and then shows you
 *  the folders it is about to process so you can cancel.
 *
 *  SINGLE mode is the old behaviour: one input folder, one output folder.
 *
 *  ---------------------------------------------------------------------
 *  EXPECTED INPUT FILE NAMES
 *  ---------------------------------------------------------------------
 *  Gen5 names an unstitched tile:
 *
 *      <Well><ROI>_<set>_<channelIdx>_<tile>_<ChannelName>_<seq>.tif
 *
 *      A1ROI1_04_1_6_Red_001.tif      <- channelIdx 1 = Red,   tile 6
 *      A1ROI1_04_2_6_Green_001.tif    <- channelIdx 2 = Green, tile 6
 *      A1ROI1_04_3_6_Blue_001.tif     <- channelIdx 3 = Blue,  tile 6
 *
 *  So BOTH the channel-name token AND the channel-index token differ
 *  between the three reads of the same field. The macro therefore builds a
 *  field key by dropping the channel name and the single-digit token two
 *  positions in front of it. The old stitched names
 *  (<set>_-1_1_1_Stitched[Read 2-Red]_001.tif) follow the same rule and
 *  still group correctly.
 *
 *  >>> ON THE FIRST RUN, CHECK THE LOG. It prints the R/G/B triplet for the
 *  >>> first few fields. If the three files listed are not the same field,
 *  >>> stop and tell me the real naming pattern.
 *
 *  ---------------------------------------------------------------------
 *  WHAT IT DOES, PER FIELD
 *  ---------------------------------------------------------------------
 *   1. opens the R, G, B reads and merges them into a true RGB image
 *   2. per-channel white balance: the Nth percentile of each channel is
 *      scaled to a common target grey. This removes tile-to-tile
 *      illumination and colour-cast differences, which is what makes a
 *      single fixed threshold usable across the whole batch.
 *   3. QC metrics on the grey image (background, SD, Sobel focus score)
 *   4. tissue mask = anything darker than the tissue cutoff
 *   5. Colour Deconvolution, vectors = [H DAB]
 *         Colour_1 = Haematoxylin, Colour_2 = DAB, Colour_3 = residual
 *   6. Subtract Background (light) on the H and DAB channels
 *   7. threshold -> restrict to tissue -> despeckle / fill holes / watershed
 *      -> Analyze Particles, filtered on SIZE *and* CIRCULARITY
 *      =>  COUNT + area for each channel
 *
 *  Deconvolved images are 8-bit TRANSMITTANCE: 255 = white = no stain,
 *  0 = maximal stain. "Positive" therefore means pixel value <= threshold.
 *
 *  ---------------------------------------------------------------------
 *  CIRCULARITY FILTER
 *  ---------------------------------------------------------------------
 *  Circularity = 4*pi*area/perimeter^2, so 1.00 is a perfect circle and
 *  long, thin or ragged objects score low. Each channel now takes its own
 *  min and max, which is the usual way to drop stroma, folds, edges and
 *  scratch artefacts without having to tighten the size range.
 *
 *    - a channel left at 0.00 - 1.00 is not shape-filtered at all
 *    - typical starting points: nuclei 0.50 - 1.00, membranous CD3+ cells
 *      0.30 - 1.00 (rings score lower than you would expect; raise the
 *      minimum only after looking at the QC masks)
 *    - a MAXIMUM below 1.00 is mainly useful for throwing out the tiny,
 *      perfectly round specks that survive despeckling
 *
 *  The mean circularity of the objects that were ACCEPTED is written out
 *  per field (H_mean_circ / DAB_mean_circ), so the cutoffs can be chosen
 *  from the data instead of guessed. The pixel area that survives the size
 *  and shape filters is reported too (H_filt_px / DAB_filt_px); comparing
 *  it with H_pos_px / DAB_pos_px tells you how much the filters removed.
 *
 *  ---------------------------------------------------------------------
 *  DESTAIN QC  (fields swamped by non-specific DAB)
 *  ---------------------------------------------------------------------
 *  A section that did not destain properly carries brown everywhere, not
 *  just on the T cells. Dialog 4 measures that directly and flags the
 *  fields where it is bad. Four numbers are taken on the DAB channel
 *  BEFORE the rolling-ball subtraction, inside the tissue mask only --
 *  the subtraction is designed to flatten exactly this kind of broad,
 *  diffuse staining, so a haze measured after it is an under-estimate:
 *
 *    DAB_raw_med_tissue   median transmittance of the tissue. Real CD3+
 *                         cells are a small share of the pixels, so the
 *                         median is essentially the haze level: clean
 *                         sections sit near the white point (240-255),
 *                         a failed destain drops it.
 *    DAB_tinted_pct       % of tissue darker than the tint cutoff.
 *    DAB_bg_gray          mean transmittance of the tissue that is NOT
 *                         part of a detected object, i.e. the gaps
 *                         between the cells. The single most direct
 *                         measure of "brown where there should be none".
 *    DAB_pos_gray /       mean inside the objects, and bg minus pos.
 *    DAB_contrast         Low contrast with a dark background means the
 *                         objects are not standing out of a haze; high
 *                         contrast with a light background is real stain.
 *
 *  All four are only comparable BETWEEN tiles because each tile's background
 *  was normalised to wbTarget first. With "Normalise each field's background"
 *  switched off they drift with the illumination and a cutoff read off one
 *  field will not transfer to the next.
 *
 *  Flagged fields are written to the table as DAB_destain_flag =
 *  too_much_DAB (with DAB_destain_why naming the tests they failed) and,
 *  if the checkbox is on, their RGB image and DAB mask are saved to
 *  QC_tooMuchDAB/ whatever the QC-every-Nth setting says. Nothing is
 *  deleted and no row is withheld: the R script does the dropping.
 *
 *  >>> ON THE FIRST RUN LEAVE ALL FIVE FLAG CUTOFFS AT 0. The columns are
 *  >>> still measured and written, so you can read the cutoffs off your
 *  >>> own data (panel 01 in the R script, or sort the CSV on
 *  >>> DAB_raw_med_tissue) instead of guessing them.
 *
 *  ---------------------------------------------------------------------
 *  CALIBRATE BEFORE YOU TRUST A BATCH
 *  ---------------------------------------------------------------------
 *   Run once with "analyse only every Nth field" = 10 and QC every 1, with
 *   both circularity ranges wide open at 0.00 - 1.00, and adjust Thr_DAB /
 *   the DAB size range until the CD3+ cells you can see by eye are the ones
 *   in the mask. Then look at DAB_mean_circ, tighten the shape range, and
 *   re-run the same stride to confirm you are only losing the objects you
 *   meant to lose. Only then run the whole folder.
 *
 *   Use the STRIDE for this, not the field limit. A limit takes a block of
 *   the first N fields, which on a tiled scan is one corner of one ROI: the
 *   same tissue, the same illumination, often the same edge artefact. A
 *   stride of 10 takes the same number of fields spread over every ROI on
 *   both slides, which is what a threshold actually has to survive.
 *
 *   Either setting makes the run a TEST PASS: the table goes to
 *   CD3_perField_summary_TEST.csv instead of CD3_perField_summary.csv. The
 *   R script reads only the latter, so a part-run cannot be mistaken for a
 *   finished one and a test cannot overwrite a real summary. Rename the file
 *   if you do want a strided table analysed.
 * =========================================================================== */


// --------------------------------------------------------------------------
// GLOBALS  (must be declared with var so the helper functions can see them)
// --------------------------------------------------------------------------
var inDir      = "";
var outDir     = "";
var maskDir    = "";
var allFiles   = newArray(0);

// batch over folders (dialog 1)
var MODE_BATCH  = "Batch: every subfolder, results into each";
var MODE_SINGLE = "Single: one folder, results where I choose";

var recurse    = true;
var skipStr    = "Stitched";

var wbOn       = true;
var wbPct      = 98;
var wbTarget   = 248;

var rolling    = 50;
var plugName   = "Colour Deconvolution";
var thrMode    = "Fixed";
var despeckle  = true;
var saveEvery  = 25;
var stride     = 1;      // analyse every Nth field only (1 = all); test pass
var qcThis     = false;
var curTag     = "";
var qcName     = "";     // sanitised name used for QC output files

// set by quantify()
var qCount     = 0;      // accepted particle count
var qAreaPx    = 0;      // thresholded px inside tissue, before size filter
var qAreaFilt  = 0;      // px belonging to accepted particles
var qMeanGray  = 0;      // mean transmittance inside tissue
var qMeanCirc  = 0;      // mean circularity of the accepted particles

// set by quantify(), measured BEFORE background subtraction  (destain QC)
var qRawMean   = 0;      // mean transmittance in tissue, raw channel
var qRawMed    = 0;      // median transmittance in tissue, raw channel
var qTintPct   = 0;      // % of tissue darker than hazeCut, raw channel
var qBgGray    = 0;      // mean transmittance of tissue that is NOT positive
var qPosGray   = 0;      // mean transmittance inside the positive objects
var qHoldMask  = false;  // keep a copy of the object mask open for the caller

// destain QC (dialog 4). A cutoff of 0 switches that test off; the numbers
// it is based on are measured and written to the table either way.
var hazeCut     = 210;   // raw transmittance <= this counts as "tinted"
var hazeMedCut  = 0;     // flag if DAB_raw_med_tissue <= this
var hazeTintCut = 0;     // flag if DAB_tinted_pct     >= this
var hazeBgCut   = 0;     // flag if DAB_bg_gray        <= this
var dabAreaCut  = 0;     // flag if DAB_pct_tissue     >= this
var dabRejCut   = 0;     // flag if DAB_pct_rejected   >= this
var qcFlagged   = true;  // save QC images for every flagged field
var destainOn   = false; // any of the five cutoffs is in use
var dabDir      = "";    // where the flagged fields' QC images go

// channel-name tokens (tile form and old stitched form)
var TOK_R1 = "_Red_";
var TOK_R2 = "-Red]";
var TOK_G1 = "_Green_";
var TOK_G2 = "-Green]";
var TOK_B1 = "_Blue_";
var TOK_B2 = "-Blue]";


// --------------------------------------------------------------------------
// SETUP
// --------------------------------------------------------------------------
requires("1.53c");

setOption("BlackBackground", true);
run("Options...", "iterations=1 count=1 black");      // masks: 255 = object
// "shape" is what puts the Circ. column in the Results table, which the
// circularity filter and the per-field mean circularity both rely on.
run("Set Measurements...", "area mean shape redirect=None decimal=3");
run("Input/Output...", "jpeg=85 gif=-1 file=.csv save_column");
setForegroundColor(255, 255, 255);

// --------------------------------------------------------------------------
// DIALOG 1: what to process
// --------------------------------------------------------------------------
Dialog.create("CD3 per-field quantification  (1/4)  what to process");
Dialog.addMessage("BATCH: pick the PARENT folder, the one holding one folder\n" +
                  "per slide pair (Con-Con-1-Con-Con-2, KO-SN011-1-KO-SN011-2).\n" +
                  "Each is quantified separately and its CSV, log and QC images\n" +
                  "are written inside it. The R script reads the design off the\n" +
                  "folder its CSV sits in, so this needs no further setup.\n" +
                  " \n" +
                  "SINGLE: the old behaviour, one input and one output folder.");
Dialog.addChoice("Mode", newArray(MODE_BATCH, MODE_SINGLE), MODE_BATCH);
Dialog.addString("Results subfolder in each (blank = the folder itself)",
                 "Analysis", 20);
Dialog.addString("Skip folders whose name contains (comma separated)",
                 "Analysis,New pipeline,QC_,Stitched", 44);
Dialog.addCheckbox("Skip timestamped acquisition folders " +
                   "(261118_095608_...)", false);
Dialog.show();

modeStr   = Dialog.getChoice();
resultSub = Dialog.getString();
skipDirs  = Dialog.getString();
skipAcq   = Dialog.getCheckbox();

resultSub = trimStr(resultSub);
isBatch   = (modeStr == MODE_BATCH);

rootsIn  = newArray(0);     // folder holding the TIFFs
rootsOut = newArray(0);     // where that folder's results go
parentDir = "";

if (isBatch) {
    parentDir = getDirectory("Select the PARENT folder of the design folders");
    subs = listSubfolders(parentDir);
    rootsIn  = newArray(subs.length);
    rootsOut = newArray(subs.length);
    nRoots   = 0;
    nSkipDir = 0;
    skipList = "";
    lst      = "";
    for (i = 0; i < subs.length; i++) {
        nm   = subs[i];
        drop = false;
        if (skipAcq) {
            aq = isAcqName(nm);                 // assign first (parser note)
            if (aq) drop = true;
        }
        if (!drop) {
            hit = containsAny(nm, skipDirs);
            if (hit) drop = true;
        }
        if (drop) {
            nSkipDir++;
            skipList = skipList + "   skipped: " + nm + "\n";
            continue;
        }
        rootsIn[nRoots]  = parentDir + nm + File.separator;
        if (resultSub == "") rootsOut[nRoots] = rootsIn[nRoots];
        else rootsOut[nRoots] = rootsIn[nRoots] + resultSub + File.separator;
        if (nRoots < 20) lst = lst + "   " + nm + "\n";
        nRoots++;
    }
    if (nRoots == 0)
        exit("No folders left to process in:\n" + parentDir +
             "\n\nEvery subfolder was skipped, or there are none. Check the\n" +
             "skip list and the timestamped-folder checkbox in dialog 1.");

    rootsIn  = Array.trim(rootsIn,  nRoots);
    rootsOut = Array.trim(rootsOut, nRoots);

    // show what is about to run, so a wrong parent folder can be cancelled
    if (nRoots > 20) lst = lst + "   ... and " + (nRoots - 20) + " more\n";
    Dialog.create("CD3: folders to process");
    Dialog.addMessage(nRoots + " folder(s) will be quantified, one run each:");
    Dialog.addMessage(lst);
    if (nSkipDir > 0) {
        Dialog.addMessage(nSkipDir + " folder(s) skipped:");
        Dialog.addMessage(skipList);
    }
    Dialog.addMessage("Cancel if any of these are raw acquisition folders:\n" +
                      "they hold the same images again, so the fields would\n" +
                      "be counted twice.");
    Dialog.show();
} else {
    inDir  = getDirectory("Select the folder containing the per-field TIFFs");
    outDir = getDirectory("Select a folder for the results");
    rootsIn  = newArray(1);  rootsIn[0]  = inDir;
    rootsOut = newArray(1);  rootsOut[0] = outDir;
    parentDir = outDir;
}

// ---- dialog 2: input and preprocessing -----------------------------------
Dialog.create("CD3 per-field quantification  (2/4)  input and preprocessing");
Dialog.addMessage("Fields are grouped from file names of the form\n" +
                  "    A1ROI1_04_1_6_Red_001.tif  /  _2_6_Green_  /  _3_6_Blue_\n" +
                  "Check the Log after the run to confirm the triplets are correct.");
Dialog.addCheckbox("Search subfolders", true);
Dialog.addString("Skip files/folders whose name contains", "Stitched", 20);
Dialog.addNumber("Pixel size override (um per pixel, 0 = use file calibration)", 0.7);
Dialog.addMessage("--- per-field background normalisation (white balance) ---");
Dialog.addCheckbox("Normalise each field's background", true);
Dialog.addNumber("Background percentile (per channel)", 98);
Dialog.addNumber("Target background grey value", 248);
Dialog.addMessage("--- tissue mask ---");
Dialog.addNumber("Tissue cutoff (grey <= this counts as tissue)", 230);
Dialog.addCheckbox("Blank near-black padding (stitched images only)", false);
Dialog.addNumber("   padding cutoff (grey <= this is painted white)", 10);
Dialog.addMessage("--- run control ---");
Dialog.addMessage("For a test pass use the STRIDE, not the field limit: every\n" +
                  "Nth field is spread over every ROI on both slides, while the\n" +
                  "first N are one corner of one ROI. Either setting writes\n" +
                  "CD3_perField_summary_TEST.csv, which the R script does not\n" +
                  "read, so a part-run cannot be taken for a finished one.");
Dialog.addNumber("TEST: analyse only every Nth field (1 = every field)", 1);
Dialog.addNumber("Process only the first N fields PER FOLDER (0 = all)", 0);
Dialog.addNumber("Save QC images for every Nth field analysed (0 = none)", 5);
Dialog.show();

recurse   = Dialog.getCheckbox();
wbOn      = Dialog.getCheckbox();
doPad     = Dialog.getCheckbox();
skipStr   = Dialog.getString();
pxOverride = Dialog.getNumber();
wbPct     = Dialog.getNumber();
wbTarget  = Dialog.getNumber();
tisCut    = Dialog.getNumber();
padCut    = Dialog.getNumber();
stride    = Dialog.getNumber();
limitN    = Dialog.getNumber();
saveEvery = Dialog.getNumber();

// the stride indexes the field list, so it has to be a whole number >= 1
stride = floor(stride);
if (stride < 1) stride = 1;

// either kind of part-run is a test, and must not land on the real CSV
isTest = false;
if (stride > 1 || limitN > 0) isTest = true;

// ---- dialog 3: stain detection -------------------------------------------
Dialog.create("CD3 per-field quantification  (3/4)  stain detection");
Dialog.addMessage("Deconvolved images are transmittance: 255 = no stain, 0 = max stain.");
Dialog.addMessage("Circularity = 4*pi*area/perimeter^2  (1.00 = perfect circle).\n" +
                  "Leave a channel at 0.00 - 1.00 to switch its shape filter off.");
Dialog.addChoice("Deconvolution plugin",
    newArray("Colour Deconvolution", "Colour Deconvolution2"), "Colour Deconvolution");
Dialog.addNumber("Rolling-ball radius (pixels)", 50);
Dialog.addChoice("Threshold mode",
    newArray("Fixed", "Otsu", "Default", "Triangle", "Li", "Yen", "MaxEntropy"), "Fixed");
Dialog.addNumber("Fixed threshold, Haematoxylin (positive = 0 ... value)", 175);
Dialog.addNumber("Fixed threshold, DAB (positive = 0 ... value)", 140);
Dialog.addMessage("--- haematoxylin objects (nuclei; used to drop empty fields) ---");
Dialog.addNumber("H  min object size (um^2)", 10);
Dialog.addNumber("H  max object size (um^2, 0 = no maximum)", 30);
Dialog.addNumber("H  min circularity", 0.5, 2, 5, "");
Dialog.addNumber("H  max circularity", 1.00, 2, 5, "");
Dialog.addCheckbox("H  watershed (split touching nuclei)", true);
Dialog.addNumber("H  typical nucleus area (um^2, for area-based estimate)", 40);
Dialog.addMessage("--- DAB objects (CD3+ T cells) ---");
Dialog.addNumber("DAB min object size (um^2)", 30);
Dialog.addNumber("DAB max object size (um^2, 0 = no maximum)", 200);
Dialog.addNumber("DAB min circularity", 0.20, 2, 5, "");
Dialog.addNumber("DAB max circularity", 1.00, 2, 5, "");
Dialog.addCheckbox("DAB fill holes (membrane stain forms rings)", true);
Dialog.addCheckbox("DAB watershed (split touching T cells)", true);
Dialog.addNumber("DAB typical cell area (um^2, for area-based estimate)", 50);
Dialog.addMessage("--- shared ---");
Dialog.addCheckbox("Despeckle masks (removes single-pixel noise)", true);
Dialog.show();

plugName  = Dialog.getChoice();
thrMode   = Dialog.getChoice();
hWS       = Dialog.getCheckbox();
dFill     = Dialog.getCheckbox();
dWS       = Dialog.getCheckbox();
despeckle = Dialog.getCheckbox();
rolling   = Dialog.getNumber();
thrH      = Dialog.getNumber();
thrD      = Dialog.getNumber();
hMinUm    = Dialog.getNumber();
hMaxUm    = Dialog.getNumber();
hCircMin  = Dialog.getNumber();
hCircMax  = Dialog.getNumber();
hCellUm   = Dialog.getNumber();
dMinUm    = Dialog.getNumber();
dMaxUm    = Dialog.getNumber();
dCircMin  = Dialog.getNumber();
dCircMax  = Dialog.getNumber();
dCellUm   = Dialog.getNumber();

// Analyze Particles only accepts circularity inside 0.00 - 1.00 and with
// min <= max, so tidy the four numbers once here rather than per field.
// (See the IJ1 PARSER NOTE below: a user-function result is assigned
// straight to a variable, never used inside a larger expression.)
hCircMin = clamp01(hCircMin);
hCircMax = clamp01(hCircMax);
dCircMin = clamp01(dCircMin);
dCircMax = clamp01(dCircMax);
if (hCircMin > hCircMax) { swapTmp = hCircMin; hCircMin = hCircMax; hCircMax = swapTmp; }
if (dCircMin > dCircMax) { swapTmp = dCircMin; dCircMin = dCircMax; dCircMax = swapTmp; }

// ---- dialog 4: destain QC (non-specific DAB) -----------------------------
Dialog.create("CD3 per-field quantification  (4/4)  destain QC");
Dialog.addMessage("Catches fields and whole tumours that did not destain:\n" +
                  "brown over the whole section rather than on the T cells.\n" +
                  "Measured on the DAB channel BEFORE background subtraction,\n" +
                  "inside the tissue mask. 255 = white = no stain.");
Dialog.addMessage("--- LEAVE EVERY CUTOFF AT 0 ON THE FIRST RUN ---\n" +
                  "The columns are written anyway, so the cutoffs can be read\n" +
                  "off your own data instead of guessed.");
Dialog.addNumber("Tint cutoff: raw DAB transmittance <= this is 'tinted'", 185);
Dialog.addNumber("FLAG if median DAB transmittance in tissue <= (0 = off)", 0);
Dialog.addNumber("FLAG if tinted tissue >= this % of tissue (0 = off)", 0);
Dialog.addNumber("FLAG if non-object tissue mean (DAB_bg_gray) <= (0 = off)", 0);
Dialog.addNumber("FLAG if thresholded DAB area >= this % of tissue (0 = off)", 0);
Dialog.addNumber("FLAG if size/shape filters rejected >= this % of DAB (0 = off)", 0);
Dialog.addCheckbox("Save RGB + DAB mask for EVERY flagged field", true);
Dialog.show();

hazeCut     = Dialog.getNumber();
hazeMedCut  = Dialog.getNumber();
hazeTintCut = Dialog.getNumber();
hazeBgCut   = Dialog.getNumber();
dabAreaCut  = Dialog.getNumber();
dabRejCut   = Dialog.getNumber();
qcFlagged   = Dialog.getCheckbox();

// the tint cutoff indexes a 256-bin histogram, so it has to be a whole
// number inside 0 - 255
hazeCut = floor(hazeCut);
if (hazeCut < 0)   hazeCut = 0;
if (hazeCut > 255) hazeCut = 255;

destainOn = false;
if (hazeMedCut > 0 || hazeTintCut > 0 || hazeBgCut > 0 ||
    dabAreaCut > 0 || dabRejCut  > 0) destainOn = true;

// --------------------------------------------------------------------------
// SETTINGS, PRINTED ONCE
// --------------------------------------------------------------------------
print("\\Clear");
print("CD3 / H-DAB per-field quantification");
modeNote = "   (single folder)";
if (isBatch) modeNote = "   (batch, one run per folder)";
print("Folders: " + rootsIn.length + modeNote);
print("Size   : H " + hMinUm + "-" + hMaxUm + " um^2   DAB " +
      dMinUm + "-" + dMaxUm + " um^2   (0 = no maximum)");
print("Circ.  : H " + d2s(hCircMin, 2) + "-" + d2s(hCircMax, 2) +
      "   DAB " + d2s(dCircMin, 2) + "-" + d2s(dCircMax, 2) +
      "   (0.00-1.00 = no shape filter)");
if (destainOn)
    print("Destain: flag if med<=" + hazeMedCut + " | tint>=" + hazeTintCut +
          "% (tint cutoff " + hazeCut + ") | bg<=" + hazeBgCut +
          " | DAB area>=" + dabAreaCut + "% | rejected>=" + dabRejCut + "%");
else
    print("Destain: measured only, no field flagged (all cutoffs 0)");
if (isTest) {
    print("");
    print("*** TEST PASS ***");
    if (stride > 1) print("  every " + stride + "th field only");
    if (limitN > 0) print("  stopping after " + limitN + " field(s) per folder");
    print("  writing CD3_perField_summary_TEST.csv, which the R script ignores");
}

batchLog = "";
nFolderDone = 0;


// ==========================================================================
// ONE PASS PER FOLDER
// Everything inside this loop used to be the whole macro; inDir and outDir
// are re-pointed at each folder in turn, so each gets its own CSV, log,
// QC_masks and QC_tooMuchDAB.
// ==========================================================================
for (rr = 0; rr < rootsIn.length; rr++) {

    inDir  = rootsIn[rr];
    outDir = rootsOut[rr];
    if (!File.exists(outDir)) File.makeDirectory(outDir);
    if (!File.exists(outDir))
        exit("Could not create the results folder:\n" + outDir +
             "\n\nIs the drive read-only, or the path too long?");
    logMark = lengthOf(getInfo("log"));   // where this folder's log starts
    nFolderDone++;

    maskDir = outDir + "QC_masks" + File.separator;
    if (saveEvery > 0 && !File.exists(maskDir)) File.makeDirectory(maskDir);

    dabDir = outDir + "QC_tooMuchDAB" + File.separator;
    if (destainOn && qcFlagged && !File.exists(dabDir)) File.makeDirectory(dabDir);


    // --------------------------------------------------------------------------
    // COLLECT FILES  (optionally recursing into subfolders)
    // --------------------------------------------------------------------------
    print("");
    print("------------------------------------------------------------------");
    print("[" + (rr + 1) + "/" + rootsIn.length + "]  " + inDir);
    print("Output : " + outDir);
    showStatus("Indexing files...");

    allFiles = newArray(0);
    listFilesRec("");
    print("TIFFs found : " + allFiles.length);

    // keep only files that carry a channel token, and build the field key
    nCand   = 0;
    candRel = newArray(allFiles.length);
    candKey = newArray(allFiles.length);
    candCh  = newArray(allFiles.length);
    candFld = newArray(allFiles.length);
    for (i = 0; i < allFiles.length; i++) {
        rel = allFiles[i];
        bn  = baseName(rel);
        ch  = fileChannel(bn);
        if (ch == "") continue;                       // BrightField, etc.
        k = fieldKey(bn);
        if (k == "") continue;
        // IJ1 PARSER NOTE: the return value of a user-defined function may only be
        // assigned straight to a variable. Using it inside a larger expression
        // (concatenation, comparison, as an argument) raises
        // "Numeric return value expected". So: assign first, then use.
        dn = dirName(rel);
        fl = fieldOf(bn);
        candRel[nCand] = rel;
        candKey[nCand] = dn + "||" + k;               // folder-scoped key
        candCh[nCand]  = ch;
        candFld[nCand] = fl;
        nCand++;
    }
    candRel = Array.trim(candRel, nCand);
    candKey = Array.trim(candKey, nCand);
    candCh  = Array.trim(candCh,  nCand);
    candFld = Array.trim(candFld, nCand);
    print("R/G/B files : " + nCand);

    if (nCand == 0) {
        // one empty folder must not end the batch
        print("SKIPPED this folder: no Red/Green/Blue TIFFs recognised.");
        print("  Expected names like  A1ROI1_04_1_6_Red_001.tif");
        print("  Check the TOK_* tokens at the top of the macro.");
        batchLog = batchLog + "  no RGB TIFFs : " + inDir + "\n";
        continue;
    }

    // Sort by key so the three reads of one field sit next to each other.
    //
    // IJ1 PARSER NOTE 2: the macro language does NOT short-circuit && or ||, it
    // always evaluates both operands. So a guard of the form
    //     while (q + 1 < nCand && sortedKey[q + 1] == sortedKey[p])
    // still reads sortedKey[nCand] and dies with "Index out of range" on the last
    // group. Instead the sorted keys are copied into an array one element longer
    // than the data and the extra slot holds a sentinel that cannot match any real
    // key, so the walk stops on its own with no guard at all.
    ord  = Array.rankPositions(candKey);
    sIdx = newArray(nCand);                  // sIdx[i] -> row in candRel/candCh/...
    sKey = newArray(nCand + 1);              // sKey[nCand] is the sentinel
    for (i = 0; i < nCand; i++) {
        sIdx[i] = ord[i];
        sKey[i] = candKey[ord[i]];
    }
    sKey[nCand] = "||||END_OF_LIST||||";


    // --------------------------------------------------------------------------
    // MAIN LOOP  -- one iteration per field
    // --------------------------------------------------------------------------
    TBL = "CD3_perField";
    if (isOpen(TBL)) close(TBL);             // a table left over from the last folder
    Table.create(TBL);
    row      = 0;
    nSkipped = 0;
    nDabFlag = 0;
    csv      = outDir + "CD3_perField_summary.csv";
    if (isTest) csv = outDir + "CD3_perField_summary_TEST.csv";

    // count fields up front so the progress bar is meaningful
    nFields = 0;
    p = 0;
    while (p < nCand) {
        q = p;
        while (sKey[q + 1] == sKey[p]) q++;      // sentinel stops this safely
        nFields++;
        p = q + 1;
    }
    print("Fields      : " + nFields);
    if (stride > 1) {
        nPlan = floor((nFields + stride - 1) / stride);
        if (limitN > 0 && limitN < nPlan) nPlan = limitN;
        print("Analysing   : every " + stride + "th, so about " + nPlan);
    } else if (limitN > 0) {
        print("Analysing   : the first " + limitN);
    }
    print("");

    setBatchMode(true);
    p = 0;
    fieldNo = 0;
    while (p < nCand) {

        // ---- the block of files sharing this field key -----------------------
        q = p;
        while (sKey[q + 1] == sKey[p]) q++;      // sentinel stops this safely

        key    = sKey[p];
        folder = substring(key, 0, indexOf(key, "||"));
        fkey   = substring(key, indexOf(key, "||") + 2);

        rf = ""; gf = ""; bf = ""; fldTok = "";
        for (j = p; j <= q; j++) {
            idx = sIdx[j];
            if (candCh[idx] == "R" && rf == "") { rf = candRel[idx]; fldTok = candFld[idx]; }
            if (candCh[idx] == "G" && gf == "") gf = candRel[idx];
            if (candCh[idx] == "B" && bf == "") bf = candRel[idx];
        }
        p = q + 1;

        fieldNo++;

        // TEST PASS: take every Nth field rather than a block of the first N,
        // so the sample is spread over every ROI instead of one corner of one.
        // Field 1 is always taken, then 1 + stride, 1 + 2*stride, and so on.
        if (stride > 1) {
            if (((fieldNo - 1) % stride) != 0) continue;
        }
        // The limit counts fields actually QUANTIFIED, not fields scanned, so
        // it still delivers limitN of them when a stride is thinning the list
        // or an incomplete triplet has been skipped.
        if (limitN > 0 && row >= limitN) { fieldNo--; break; }

        showProgress(fieldNo, nFields);
        showStatus("Field " + fieldNo + "/" + nFields + "  " + fkey);

        if (rf == "" || gf == "" || bf == "") {
            print("SKIPPED " + fkey + "  -- incomplete RGB triplet");
            print("        R=" + rf + " | G=" + gf + " | B=" + bf);
            nSkipped++;
            continue;
        }
        if (fieldNo <= 3) {                            // verification for the user
            print("Field " + fieldNo + "  key = " + fkey);
            print("   R: " + rf);
            print("   G: " + gf);
            print("   B: " + bf);
        }

        curTag = fkey;
        qcThis = false;                          // "%" by zero must not be reached
        // Counted over the fields actually quantified rather than over the
        // scan, so "every 25th" still means every 25th image you end up with
        // once a stride, a limit or a bad triplet has thinned the list.
        if (saveEvery > 0) qcThis = ((row % saveEvery) == 0);

        // assign user-function results to variables here, once, so that the rest
        // of the loop only ever uses plain variables (see IJ1 PARSER NOTE above)
        sl     = slideOf(fkey);
        ro     = roiOf(fkey);
        qcName = safeName(folder, fkey);
        bnR    = baseName(rf);
        fnum   = parseInt(fldTok);

        close("*");

        // ---- open the three reads, force 8-bit on a SHARED range -------------
        open(inDir + rf); rename("CH_R");
        open(inDir + gf); rename("CH_G");
        open(inDir + bf); rename("CH_B");
        chNames = newArray("CH_R", "CH_G", "CH_B");

        selectWindow("CH_R");
        bd = bitDepth();
        if (bd == 24) {
            for (j = 0; j < 3; j++) { selectWindow(chNames[j]); run("8-bit"); }
        } else if (bd != 8) {
            mx = 0;
            for (j = 0; j < 3; j++) {
                selectWindow(chNames[j]);
                resetMinAndMax();
                getStatistics(aa, mm, mn, mxv);
                if (mxv > mx) mx = mxv;
            }
            for (j = 0; j < 3; j++) {
                selectWindow(chNames[j]);
                setMinAndMax(0, mx);
                run("8-bit");
            }
            if (fieldNo <= 3)
                print("   (converted " + bd + "-bit to 8-bit, shared range 0-" + mx + ")");
        }

        // ---- per-channel background normalisation ----------------------------
        bgR = NaN; bgG = NaN; bgB = NaN;
        if (wbOn) {
            bgR = wbChannel("CH_R");
            bgG = wbChannel("CH_G");
            bgB = wbChannel("CH_B");
        }

        // ---- merge -> RGB ----------------------------------------------------
        run("Merge Channels...", "c1=CH_R c2=CH_G c3=CH_B create");
        rename("comp");
        run("Stack to RGB");
        tmp = getTitle();
        close("comp");
        selectWindow(tmp);
        rename("RGB");

        if (pxOverride > 0)
            run("Set Scale...", "distance=1 known=" + pxOverride + " pixel=1 unit=um");

        getPixelSize(unit, pw, ph);
        W = getWidth(); Hh = getHeight();
        pxArea = pw * ph;
        if (pxArea <= 0) pxArea = 1;
        isUm = isMicron(unit);
        if (fieldNo == 1)
            print("   calibration: 1 px = " + d2s(pw, 5) + " x " + d2s(ph, 5) +
                  " " + unit + "   (px area = " + d2s(pxArea, 6) + " " + unit + "^2)");

        // size limits in pixels
        hMinPx = hMinUm / pxArea;  hMaxPx = hMaxUm / pxArea;
        dMinPx = dMinUm / pxArea;  dMaxPx = dMaxUm / pxArea;

        // ---- grey image + QC metrics ----------------------------------------
        selectWindow("RGB");
        run("Select None");
        run("Duplicate...", "title=gray");
        run("8-bit");
        getStatistics(gArea, gMean, gMin, gMax, gSD);

        run("Duplicate...", "title=edges");
        run("Find Edges");
        getStatistics(eArea, eMean, eMin, eMax, eSD);
        close("edges");

        // ---- optional: paint near-black padding white ------------------------
        padPx = 0;
        if (doPad) {
            selectWindow("gray");
            run("Duplicate...", "title=padMask");
            setThreshold(0, padCut);
            run("Convert to Mask");
            if (is("Inverting LUT")) run("Invert LUT");
            getHistogram(vv, cc, 256);
            padPx = cc[255];
            if (padPx > 0 && padPx < W * Hh) {
                run("Create Selection");
                selectWindow("RGB");
                run("Restore Selection");
                setForegroundColor(255, 255, 255);
                run("Fill", "slice");
                run("Select None");
                selectWindow("gray");
                run("Restore Selection");
                run("Fill", "slice");
                run("Select None");
            }
            close("padMask");
        }

        // ---- tissue mask -----------------------------------------------------
        selectWindow("gray");
        run("Select None");
        if (doPad) setThreshold(padCut + 1, tisCut);
        else       setThreshold(0, tisCut);
        run("Convert to Mask");
        rename("validMask");
        if (is("Inverting LUT")) run("Invert LUT");
        getHistogram(vv, cc, 256);
        validPx = cc[255];

        // ---- colour deconvolution, H DAB -------------------------------------
        selectWindow("RGB");
        run("Select None");
        // The destain flag is only known once the DAB channel has been
        // quantified, so when flagged fields are being collected the RGB copy is
        // made now and kept open until the end of the iteration.
        keepRGB = qcThis;
        if (destainOn && qcFlagged) keepRGB = true;
        if (keepRGB) {
            run("Duplicate...", "title=qcRGB");
            if (qcThis) {
                run("Duplicate...", "title=qcRGBsave");
                saveAs("Jpeg", maskDir + qcName + "_RGB.jpg");
                close();
            }
        }
        selectWindow("RGB");
        if (plugName == "Colour Deconvolution2")
            run("Colour Deconvolution2", "vectors=[H DAB] output=8bit_Transmittance hide");
        else
            run("Colour Deconvolution", "vectors=[H DAB] hide");

        hWin = findWindow("Colour_1");       // Haematoxylin
        dWin = findWindow("Colour_2");       // DAB
        if (hWin == "" || dWin == "") {
            setBatchMode(false);
            exit("Colour deconvolution did not produce the expected Colour_1 / Colour_2 windows.\n" +
                 "1. Try the other plugin name in the dialog\n" +
                 "   (Colour Deconvolution vs Colour Deconvolution2).\n" +
                 "2. If that fails, comment out the two setBatchMode lines -- some\n" +
                 "   builds of the plugin do not register their output in batch mode.");
        }
        c3Win = findWindow("Colour_3");
        closeIfOpen(c3Win);
        closeIfOpen("Colour Deconvolution");

        // ---- quantify --------------------------------------------------------
        qHoldMask = false;
        quantify(hWin, "H", thrH, validPx, hMinPx, hMaxPx, hCircMin, hCircMax, false, hWS);
        hCount = qCount; hPx = qAreaPx; hFilt = qAreaFilt; hMean = qMeanGray;
        hMeanCirc = qMeanCirc;
        hRawMean = qRawMean; hRawMed = qRawMed; hTint = qTintPct;
        hBg = qBgGray; hPos = qPosGray;

        // hold the DAB object mask open: it is wanted only if this field turns
        // out to be flagged, which is not known until the numbers below are in
        qHoldMask = false;
        if (destainOn && qcFlagged) qHoldMask = true;
        quantify(dWin, "DAB", thrD, validPx, dMinPx, dMaxPx, dCircMin, dCircMax, dFill, dWS);
        dCount = qCount; dPx = qAreaPx; dFilt = qAreaFilt; dMean = qMeanGray;
        dMeanCirc = qMeanCirc;
        dRawMean = qRawMean; dRawMed = qRawMed; dTint = qTintPct;
        dBg = qBgGray; dPos = qPosGray;

        // ---- derived numbers -------------------------------------------------
        hPct = 0; dPct = 0; dOverH = 0; tisPct = 0;
        if (validPx > 0) {
            hPct = 100.0 * hPx / validPx;
            dPct = 100.0 * dPx / validPx;
        }
        if (hPx > 0) dOverH = 100.0 * dPx / hPx;
        if (W * Hh > 0) tisPct = 100.0 * validPx / (W * Hh);

        tisArea = validPx * pxArea;
        hArea   = hPx * pxArea;
        dArea   = dPx * pxArea;

        // area that survived the size + circularity filters
        hFiltArea = hFilt * pxArea;
        dFiltArea = dFilt * pxArea;

        // how much of the thresholded area the filters threw away (%)
        hRej = NaN; dRej = NaN;
        if (hPx > 0) hRej = 100.0 * (hPx - hFilt) / hPx;
        if (dPx > 0) dRej = 100.0 * (dPx - dFilt) / dPx;

        // densities per mm^2 of tissue (only meaningful if the unit is microns)
        hDens = NaN; dDens = NaN;
        if (isUm && tisArea > 0) {
            mm2   = tisArea / 1000000.0;
            hDens = hCount / mm2;
            dDens = dCount / mm2;
        }

        // Area-based count estimates (robust when objects merge into clumps).
        // These deliberately use the PRE-filter area so they stay comparable
        // with earlier runs; swap in hFiltArea / dFiltArea if you would rather
        // the size and circularity filters feed the estimate as well.
        hEst = NaN; dEst = NaN;
        if (hCellUm > 0) hEst = hArea / hCellUm;
        if (dCellUm > 0) dEst = dArea / dCellUm;

        dPer100H = NaN;
        if (hCount > 0) dPer100H = 100.0 * dCount / hCount;

        // gap between the stain and the tissue it sits in. A big positive number
        // is real stain on a clean background; near zero means the objects are
        // not standing out of a haze.
        hContrast = NaN; dContrast = NaN;
        if (!isNaN(hBg) && !isNaN(hPos)) hContrast = hBg - hPos;
        if (!isNaN(dBg) && !isNaN(dPos)) dContrast = dBg - dPos;

        // ---- destain QC: is this field swamped by non-specific DAB? ----------
        dabFlag = "ok";
        dabWhy  = "none";
        if (destainOn) {
            why = "";
            if (hazeMedCut > 0 && !isNaN(dRawMed) && dRawMed <= hazeMedCut)
                why = why + "median;";
            if (hazeTintCut > 0 && !isNaN(dTint) && dTint >= hazeTintCut)
                why = why + "tinted;";
            if (hazeBgCut > 0 && !isNaN(dBg) && dBg <= hazeBgCut)
                why = why + "bg_gray;";
            if (dabAreaCut > 0 && !isNaN(dPct) && dPct >= dabAreaCut)
                why = why + "dab_area;";
            if (dabRejCut > 0 && !isNaN(dRej) && dRej >= dabRejCut)
                why = why + "rejected;";
            if (why != "") {
                dabFlag = "too_much_DAB";
                dabWhy  = why;
                nDabFlag++;
                print("   FLAG too much DAB  " + fkey + "  [" + why + "]  med=" +
                      d2s(dRawMed, 0) + " tint=" + d2s(dTint, 1) + "% bg=" +
                      d2s(dBg, 0) + " DABarea=" + d2s(dPct, 1) + "%");
                if (qcFlagged) {
                    if (isOpen("qcRGB")) {
                        selectWindow("qcRGB");
                        run("Duplicate...", "title=flagRGB");
                        saveAs("Jpeg", dabDir + qcName + "_RGB.jpg");
                        close();
                    }
                    if (isOpen("HOLD_mask")) {
                        selectWindow("HOLD_mask");
                        run("Duplicate...", "title=flagMask");
                        saveAs("PNG", dabDir + qcName + "_DAB_mask.png");
                        close();
                    }
                }
            }
        }
        closeIfOpen("HOLD_mask");
        closeIfOpen("qcRGB");

        // ---- write one row ---------------------------------------------------
        Table.set("Folder",            row, folder,        TBL);
        Table.set("Slide",             row, sl,            TBL);
        Table.set("ROI",               row, ro,            TBL);
        Table.set("Field",             row, fnum,          TBL);
        Table.set("Field_token",       row, fldTok,        TBL);
        Table.set("Field_key",         row, fkey,          TBL);
        Table.set("File_R",            row, bnR,           TBL);

        Table.set("Width_px",          row, W,             TBL);
        Table.set("Height_px",         row, Hh,            TBL);
        Table.set("Unit",              row, unit,          TBL);
        Table.set("Pixel_size",        row, pw,            TBL);
        Table.set("Pixel_area_unit2",  row, pxArea,        TBL);

        Table.set("BG_R",              row, bgR,           TBL);
        Table.set("BG_G",              row, bgG,           TBL);
        Table.set("BG_B",              row, bgB,           TBL);
        Table.set("Gray_mean",         row, gMean,         TBL);
        Table.set("Gray_SD",           row, gSD,           TBL);
        Table.set("Focus_sobel_mean",  row, eMean,         TBL);
        Table.set("Focus_sobel_SD",    row, eSD,           TBL);

        Table.set("Padding_px",        row, padPx,         TBL);
        Table.set("Tissue_px",         row, validPx,       TBL);
        Table.set("Tissue_area",       row, tisArea,       TBL);
        Table.set("Tissue_pct_field",  row, tisPct,        TBL);

        Table.set("H_count",           row, hCount,        TBL);
        Table.set("H_per_mm2_tissue",  row, hDens,         TBL);
        Table.set("H_pos_px",          row, hPx,           TBL);
        Table.set("H_pos_area",        row, hArea,         TBL);
        Table.set("H_pct_tissue",      row, hPct,          TBL);
        Table.set("H_mean_gray_tissue",row, hMean,         TBL);
        Table.set("H_est_from_area",   row, hEst,          TBL);
        Table.set("H_filt_px",         row, hFilt,         TBL);
        Table.set("H_filt_area",       row, hFiltArea,     TBL);
        Table.set("H_pct_rejected",    row, hRej,          TBL);
        Table.set("H_mean_circ",       row, hMeanCirc,     TBL);

        Table.set("DAB_count",         row, dCount,        TBL);
        Table.set("DAB_per_mm2_tissue",row, dDens,         TBL);
        Table.set("DAB_pos_px",        row, dPx,           TBL);
        Table.set("DAB_pos_area",      row, dArea,         TBL);
        Table.set("DAB_pct_tissue",    row, dPct,          TBL);
        Table.set("DAB_mean_gray_tissue", row, dMean,      TBL);
        Table.set("DAB_est_from_area", row, dEst,          TBL);
        Table.set("DAB_filt_px",       row, dFilt,         TBL);
        Table.set("DAB_filt_area",     row, dFiltArea,     TBL);
        Table.set("DAB_pct_rejected",  row, dRej,          TBL);
        Table.set("DAB_mean_circ",     row, dMeanCirc,     TBL);
        Table.set("DAB_pct_of_H_area", row, dOverH,        TBL);
        Table.set("DAB_per_100_H",     row, dPer100H,      TBL);

        // destain QC, measured before background subtraction
        Table.set("H_raw_mean_tissue",   row, hRawMean,    TBL);
        Table.set("H_raw_med_tissue",    row, hRawMed,     TBL);
        Table.set("H_tinted_pct",        row, hTint,       TBL);
        Table.set("H_bg_gray",           row, hBg,         TBL);
        Table.set("H_pos_gray",          row, hPos,        TBL);
        Table.set("H_contrast",          row, hContrast,   TBL);
        Table.set("DAB_raw_mean_tissue", row, dRawMean,    TBL);
        Table.set("DAB_raw_med_tissue",  row, dRawMed,     TBL);
        Table.set("DAB_tinted_pct",      row, dTint,       TBL);
        Table.set("DAB_bg_gray",         row, dBg,         TBL);
        Table.set("DAB_pos_gray",        row, dPos,        TBL);
        Table.set("DAB_contrast",        row, dContrast,   TBL);
        Table.set("DAB_destain_flag",    row, dabFlag,     TBL);
        Table.set("DAB_destain_why",     row, dabWhy,      TBL);

        Table.set("WhiteBalance",      row, "" + wbOn,     TBL);
        Table.set("WB_pct",            row, wbPct,         TBL);
        Table.set("WB_target",         row, wbTarget,      TBL);
        Table.set("Tissue_cutoff",     row, tisCut,        TBL);
        Table.set("Thr_mode",          row, thrMode,       TBL);
        Table.set("Thr_H",             row, thrH,          TBL);
        Table.set("Thr_DAB",           row, thrD,          TBL);
        Table.set("Rolling_ball",      row, rolling,       TBL);
        Table.set("H_min_um2",         row, hMinUm,        TBL);
        Table.set("H_max_um2",         row, hMaxUm,        TBL);
        Table.set("H_min_circ",        row, hCircMin,      TBL);
        Table.set("H_max_circ",        row, hCircMax,      TBL);
        Table.set("DAB_min_um2",       row, dMinUm,        TBL);
        Table.set("DAB_max_um2",       row, dMaxUm,        TBL);
        Table.set("DAB_min_circ",      row, dCircMin,      TBL);
        Table.set("DAB_max_circ",      row, dCircMax,      TBL);
        Table.set("Tint_cutoff",       row, hazeCut,       TBL);
        Table.set("Flag_med_cut",      row, hazeMedCut,    TBL);
        Table.set("Flag_tint_cut",     row, hazeTintCut,   TBL);
        Table.set("Flag_bg_cut",       row, hazeBgCut,     TBL);
        Table.set("Flag_dab_area_cut", row, dabAreaCut,    TBL);
        Table.set("Flag_rejected_cut", row, dabRejCut,     TBL);
        Table.set("Field_stride",      row, stride,        TBL);
        row++;

        if (fieldNo <= 3 || (fieldNo % 25) == 0)
            print("   [" + fieldNo + "] " + fkey + " : tissue " + d2s(tisPct, 1) +
                  "% | H " + hCount + " (circ " + d2s(hMeanCirc, 2) + ")" +
                  " | DAB " + dCount + " (circ " + d2s(dMeanCirc, 2) + ")");

        if ((row % 200) == 0) { Table.update(TBL); Table.save(csv, TBL); }

        close("*");
    }
    setBatchMode(false);

    Table.update(TBL);
    Table.save(csv, TBL);

    print("");
    print("Done. " + row + " field(s) quantified, " + nSkipped + " skipped.");
    batchLog = batchLog + "  " + row + " field(s), " + nDabFlag +
               " flagged too much DAB : " + inDir + "\n";
    if (isTest) batchLog = batchLog + "     (TEST PASS, _TEST.csv)\n";
    print("Saved: " + csv);
    if (isTest) {
        print("  TEST PASS: a sample of the fields, not all of them. The R");
        print("  script reads CD3_perField_summary.csv only, so this file is");
        print("  invisible to it until you re-run in full or rename it.");
    }
    if (saveEvery > 0) print("QC images: " + maskDir);
    if (destainOn) {
        print("Flagged as too much DAB: " + nDabFlag + " of " + row + " field(s)");
        if (qcFlagged && nDabFlag > 0) print("Flagged-field images: " + dabDir);
        if (nDabFlag == 0)
            print("  (none. If whole sections look brown by eye, the cutoffs are");
        if (nDabFlag == 0)
            print("   too loose: sort the CSV on DAB_raw_med_tissue and re-run.)");
    } else {
        print("Destain QC: measured only. Read DAB_raw_med_tissue / DAB_tinted_pct /");
        print("DAB_bg_gray out of the CSV, then set the dialog-4 cutoffs.");
    }
    // this folder's own slice of the log, written beside its CSV
    logTxt = getInfo("log");
    if (lengthOf(logTxt) > logMark)
        File.saveString(substring(logTxt, logMark), outDir + "CD3_perField_log.txt");
}
// ======================= end of the per-folder loop =======================

setBatchMode(false);
close("*");

print("");
print("==================================================================");
print("BATCH DONE. " + nFolderDone + " folder(s) visited.");
print(batchLog);
print("SUGGESTED FILTERING IN R");
print("  blank / off-tissue fields : Tissue_pct_field or H_pct_tissue near 0");
print("  low-cellularity fields    : H_count / H_per_mm2_tissue below a cutoff");
print("  out-of-focus fields       : low Focus_sobel_mean (check the QC JPEGs)");
print("  exposure outliers         : BG_R/BG_G/BG_B far from the batch median");
print("  T-cell outliers           : DAB_per_mm2_tissue above a cutoff");
print("  failed destain            : DAB_destain_flag, or low DAB_raw_med_tissue");
print("                              / DAB_bg_gray, or high DAB_tinted_pct");
print("  shape-filter sanity check : DAB_mean_circ vs DAB_min_circ, and");
print("                              DAB_pct_rejected (high = filters too tight)");
print("Keep A1 and B1 separate by grouping on Folder + Slide (+ ROI).");
print("");
print("In R: point INPUT_DIR at " + parentDir);
print("One CD3_perField_summary.csv per design folder = one run_id per slide");
print("pair. Leave RUN_DIR_PREFERENCE as it is; nothing was written into the");
print("timestamped acquisition folders, so there is no duplicate to resolve.");

if (rootsIn.length > 1 && isOpen("Log")) {
    selectWindow("Log");
    saveAs("Text", parentDir + "CD3_perField_batch_log.txt");
}



// ==========================================================================
// FUNCTIONS
// ==========================================================================

/* Background-subtract one deconvolved channel, threshold it, keep only what
 * is inside the tissue mask, optionally clean / fill / split it, then count
 * objects with Analyze Particles, filtering on size AND circularity.
 * Results are returned through the globals qCount, qAreaPx, qAreaFilt,
 * qMeanGray, qMeanCirc (IJ1 macros cannot return several values).  */
function quantify(win, label, fixedThr, validPx, minPx, maxPx,
                  circMin, circMax, doFill, doWS) {

    qCount = 0; qAreaPx = 0; qAreaFilt = 0; qMeanGray = NaN; qMeanCirc = NaN;
    qRawMean = NaN; qRawMed = NaN; qTintPct = NaN;
    qBgGray = NaN; qPosGray = NaN;

    selectWindow(win);
    rename(label + "_dec");
    run("Select None");

    // ---- destain QC, measured BEFORE the background subtraction ----------
    // The rolling-ball step below flattens broad, diffuse staining, which is
    // exactly what a failed destain produces, so a haze measured after it is
    // an under-estimate. These numbers are taken first, inside the tissue
    // mask only, on a copy that is kept until the object mask exists.
    if (validPx > 0) {
        run("Duplicate...", "title=" + label + "_pre");
        selectWindow("validMask");
        run("Create Selection");
        selectWindow(label + "_pre");
        run("Restore Selection");
        getStatistics(aPre, mPre);
        qRawMean = mPre;
        getHistogram(pv, pc, 256);
        tot = 0;
        for (i = 0; i < 256; i++) tot = tot + pc[i];
        if (tot > 0) {
            half = tot / 2.0;
            cum  = 0;
            med  = -1;
            for (i = 0; i < 256; i++) {
                cum = cum + pc[i];
                if (med < 0 && cum >= half) med = i;
            }
            if (med < 0) med = 255;
            qRawMed = med;
            nTint = 0;
            for (i = 0; i <= hazeCut; i++) nTint = nTint + pc[i];
            qTintPct = 100.0 * nTint / tot;
        }
        run("Select None");
        selectWindow("validMask");
        run("Select None");
    }

    // light background = white where there is no stain
    // add " disable" to the options below to switch off the smoothing step,
    // which helps preserve very small nuclei
    selectWindow(label + "_dec");
    run("Subtract Background...", "rolling=" + d2s(rolling, 0) + " light");

    // mean transmittance inside the tissue (lower = more stain)
    if (validPx > 0) {
        selectWindow("validMask");
        run("Create Selection");
        selectWindow(label + "_dec");
        run("Restore Selection");
        getStatistics(aTmp, mTmp);
        qMeanGray = mTmp;
        run("Select None");
        selectWindow("validMask");
        run("Select None");
    }

    // threshold: stain is DARK on a light background
    selectWindow(label + "_dec");
    if (thrMode == "Fixed") setThreshold(0, fixedThr);
    else                    setAutoThreshold(thrMode);
    run("Convert to Mask");
    rename(label + "_raw");
    if (is("Inverting LUT")) run("Invert LUT");

    // restrict to tissue
    imageCalculator("AND create", label + "_raw", "validMask");
    rename(label + "_pos");
    if (is("Inverting LUT")) run("Invert LUT");
    getHistogram(hv, hc, 256);
    qAreaPx = hc[255];                       // area before any size filtering

    if (validPx == 0 || qAreaPx == 0) {
        // nothing was thresholded, so every tissue pixel is "background"
        qBgGray = qRawMean;
        if (qcThis) saveAs("PNG", maskDir + qcName + "_" + label + "_mask.png");
        close();
        closeIfOpen(label + "_raw");
        closeIfOpen(label + "_dec");
        closeIfOpen(label + "_pre");
        return;
    }

    // ---- destain QC: the tissue that is NOT positive ---------------------
    // The mean transmittance of the gaps between the objects, on the raw
    // channel. Clean sections are near-white there; a failed destain is not.
    nBg = validPx - qAreaPx;
    if (isOpen(label + "_pre") && nBg > 0) {
        imageCalculator("Subtract create", "validMask", label + "_pos");
        rename(label + "_neg");
        if (is("Inverting LUT")) run("Invert LUT");
        run("Create Selection");
        selectWindow(label + "_pre");
        run("Restore Selection");
        getStatistics(aNeg, mNeg);
        qBgGray = mNeg;
        run("Select None");
        closeIfOpen(label + "_neg");
        // the mean inside the objects follows from the two means and the two
        // areas, so there is no second selection to build
        if (!isNaN(qRawMean) && !isNaN(qBgGray))
            qPosGray = (qRawMean * validPx - qBgGray * nBg) / qAreaPx;
    }
    closeIfOpen(label + "_pre");
    selectWindow(label + "_pos");

    // clean up, close rings, split touching objects
    if (despeckle) run("Despeckle");
    if (doFill)    run("Fill Holes");
    if (doWS)      run("Watershed");

    // ---- count -----------------------------------------------------------
    // NOTE on watershed + circularity: watershed cuts leave straight edges,
    // which lowers the circularity of the pieces. If you turn watershed on
    // for a channel, re-check its minimum circularity.
    szStr = d2s(minPx, 0) + "-Infinity";
    if (maxPx > 0) szStr = d2s(minPx, 0) + "-" + d2s(maxPx, 0);

    circStr = d2s(circMin, 2) + "-" + d2s(circMax, 2);

    run("Analyze Particles...", "size=" + szStr + " pixel circularity=" +
        circStr + " show=Masks display clear");

    mw = findWindow("Mask of");
    if (mw != "") {
        selectWindow(mw);
        rename(label + "_count");
        if (is("Inverting LUT")) run("Invert LUT");
        getHistogram(fv, fc, 256);
        qAreaFilt = fc[255];
    }
    qCount = nResults;

    // Mean circularity of the objects that were accepted. Set Measurements
    // includes "shape", so the Results table carries a Circ. column; use it
    // to pick the cutoffs instead of guessing them.
    if (qCount > 0) {
        sumC = 0;
        nC   = 0;
        for (i = 0; i < qCount; i++) {
            cv = getResult("Circ.", i);
            if (!isNaN(cv)) { sumC = sumC + cv; nC++; }
        }
        if (nC > 0) qMeanCirc = sumC / nC;
    }

    // keep a copy for the destain check, which can only be made once every
    // number for this field is in
    if (qHoldMask) {
        closeIfOpen("HOLD_mask");
        src = "";
        if (isOpen(label + "_count"))    src = label + "_count";
        else if (isOpen(label + "_pos")) src = label + "_pos";
        if (src != "") {
            selectWindow(src);
            run("Duplicate...", "title=HOLD_mask");
        }
    }

    if (qcThis) {
        if (isOpen(label + "_count")) selectWindow(label + "_count");
        else                          selectWindow(label + "_pos");
        saveAs("PNG", maskDir + qcName + "_" + label + "_mask.png");
        close();
    } else {
        closeIfOpen(label + "_count");
    }

    closeIfOpen(label + "_pos");
    closeIfOpen(label + "_raw");
    closeIfOpen(label + "_dec");
    closeIfOpen(label + "_pre");
    if (nResults > 0) run("Clear Results");
}

/* Keep a circularity value inside the 0.00 - 1.00 range Analyze Particles
 * will accept. A blank or nonsense entry becomes 0. */
function clamp01(v) {
    if (isNaN(v)) return 0;
    if (v < 0)    return 0;
    if (v > 1)    return 1;
    return v;
}

/* Scale one 8-bit channel so that its Nth percentile lands on wbTarget.
 * Returns the percentile value that was found (useful as a QC number). */
function wbChannel(win) {
    selectWindow(win);
    run("Select None");
    getHistogram(vals, cnts, 256);
    tot = getWidth() * getHeight();
    want = tot * wbPct / 100.0;
    cum = 0;
    bg = 255;
    for (i = 0; i < 256; i++) {
        cum = cum + cnts[i];
        if (cum >= want) { bg = i; i = 256; }
    }
    if (bg < 5) bg = 5;                       // guard against a black tile
    f = wbTarget / bg;
    if (f != 1) run("Multiply...", "value=" + d2s(f, 4));
    return bg;
}

/* Recursively add every TIFF under inDir to the global allFiles array.
 * rel is a path relative to inDir, using "/" and ending in "/" (or ""). */
function listFilesRec(rel) {
    l = getFileList(inDir + rel);
    for (i = 0; i < l.length; i++) {
        nm = l[i];
        if (startsWith(nm, ".")) continue;
        if (endsWith(nm, "/") || endsWith(nm, File.separator)) {
            if (!recurse) continue;
            if (skipStr != "" && indexOf(nm, skipStr) >= 0) continue;
            sub = replace(nm, "\\\\", "/");
            if (!endsWith(sub, "/")) sub = sub + "/";
            listFilesRec(rel + sub);
        } else {
            lf = toLowerCase(nm);
            if (!(endsWith(lf, ".tif") || endsWith(lf, ".tiff"))) continue;
            if (skipStr != "" && indexOf(nm, skipStr) >= 0) continue;
            allFiles = Array.concat(allFiles, rel + nm);
        }
    }
}

/* Which camera read is this file?  "R" / "G" / "B" / "" (not a colour read) */
function fileChannel(f) {
    if (indexOf(f, TOK_R1) >= 0 || indexOf(f, TOK_R2) >= 0) return "R";
    if (indexOf(f, TOK_G1) >= 0 || indexOf(f, TOK_G2) >= 0) return "G";
    if (indexOf(f, TOK_B1) >= 0 || indexOf(f, TOK_B2) >= 0) return "B";
    return "";
}

/* Index of the channel-name token in a "_"-split file name, or -1. */
function chTokenIndex(t) {
    c = -1;
    for (i = 0; i < t.length; i++) {
        tok = t[i];
        if (tok == "Red" || tok == "Green" || tok == "Blue") c = i;
        else if (indexOf(tok, TOK_R2) >= 0 || indexOf(tok, TOK_G2) >= 0 ||
                 indexOf(tok, TOK_B2) >= 0) c = i;
    }
    return c;
}

/* Field identity = the file name minus the channel-name token and minus the
 * 1-2 digit channel-index token that sits two positions in front of it.
 *     A1ROI1_04_1_6_Red_001.tif    ->  A1ROI1_04_6_001
 *     A1ROI1_04_2_6_Green_001.tif  ->  A1ROI1_04_6_001
 *     A1ROI1_04_3_6_Blue_001.tif   ->  A1ROI1_04_6_001        */
function fieldKey(fname) {
    base = fname;
    dot = lastIndexOf(base, ".");
    if (dot > 0) base = substring(base, 0, dot);
    t = split(base, "_");
    c = chTokenIndex(t);
    if (c < 0) return "";
    out = "";
    for (i = 0; i < t.length; i++) {
        if (i == c) continue;                                  // channel name
        if (c >= 2 && i == (c - 2)) {
            si = isSmallInt(t[i]);                             // assign first
            if (si) continue;                                  // channel index
        }
        if (out == "") out = t[i];
        else           out = out + "_" + t[i];
    }
    return out;
}

/* The tile / field number: the token immediately before the channel name. */
function fieldOf(fname) {
    base = fname;
    dot = lastIndexOf(base, ".");
    if (dot > 0) base = substring(base, 0, dot);
    t = split(base, "_");
    c = chTokenIndex(t);
    if (c >= 1) return t[c - 1];
    return "";
}

/* A1ROI1 -> "A1" */
function slideOf(fkey) {
    t = split(fkey, "_");
    if (t.length == 0) return "";
    p0 = t[0];
    i = indexOf(p0, "ROI");
    if (i > 0) return substring(p0, 0, i);
    return p0;
}

/* A1ROI1 -> "ROI1" */
function roiOf(fkey) {
    t = split(fkey, "_");
    if (t.length == 0) return "";
    p0 = t[0];
    i = indexOf(p0, "ROI");
    if (i > 0) return substring(p0, i);
    return "";
}

function isSmallInt(s) {
    n = lengthOf(s);
    if (n == 0 || n > 2) return false;
    for (i = 0; i < n; i++) {
        ch = substring(s, i, i + 1);
        if (indexOf("0123456789", ch) < 0) return false;
    }
    return true;
}

/* A file-system-safe name for QC output. */
function safeName(folder, fkey) {
    s = fkey;
    if (folder != "") s = folder + "_" + fkey;
    s = replace(s, "[^A-Za-z0-9._-]", "_");
    return s;
}

function isMicron(u) {
    lu = toLowerCase(u);
    if (indexOf(lu, "micron") >= 0) return true;
    if (lu == "um") return true;
    if (lu == "m" || lu == "mm" || lu == "cm" || lu == "nm" || lu == "pixel") return false;
    if (lengthOf(lu) == 2 && endsWith(lu, "m")) return true;   // "µm", whatever
    return false;
}

function baseName(rel) {
    p = lastIndexOf(rel, "/");
    if (p >= 0) return substring(rel, p + 1);
    return rel;
}

function dirName(rel) {
    p = lastIndexOf(rel, "/");
    if (p >= 0) return substring(rel, 0, p);
    return "";
}

/* First open image whose title contains sub, or "" if none. */
function findWindow(sub) {
    if (sub == "") return "";
    t = getList("image.titles");
    for (i = 0; i < t.length; i++)
        if (indexOf(t[i], sub) >= 0) return t[i];
    return "";
}

/* Names of the immediate subfolders of dir, without a trailing separator. */
function listSubfolders(dir) {
    out = newArray(0);
    l = getFileList(dir);
    for (i = 0; i < l.length; i++) {
        nm = l[i];
        if (startsWith(nm, ".")) continue;
        isDir = false;
        if (endsWith(nm, "/") || endsWith(nm, File.separator)) isDir = true;
        if (!isDir) continue;
        out = Array.concat(out, substring(nm, 0, lengthOf(nm) - 1));
    }
    return out;
}

/* Does this folder name start like a Gen5 acquisition folder, i.e. a 6-digit
 * date, one separator, a 6-digit time?  261118_095608_2026-11-18-CD3-...
 * Written out digit by digit rather than as a regex so that it cannot quietly
 * stop matching and let the raw folders into a batch. */
function isAcqName(nm) {
    if (lengthOf(nm) < 13) return false;
    for (i = 0; i < 6; i++) {
        ch = substring(nm, i, i + 1);
        if (indexOf("0123456789", ch) < 0) return false;
    }
    sp = substring(nm, 6, 7);
    if (sp != "_" && sp != "-" && sp != " ") return false;
    for (i = 7; i < 13; i++) {
        ch = substring(nm, i, i + 1);
        if (indexOf("0123456789", ch) < 0) return false;
    }
    return true;
}

/* Does nm contain any of the comma-separated terms in list?  Case-insensitive,
 * blank terms ignored, so a trailing comma is harmless. */
function containsAny(nm, list) {
    if (list == "") return false;
    low = toLowerCase(nm);
    t = split(list, ",");
    for (i = 0; i < t.length; i++) {
        term = trimStr(t[i]);
        if (term == "") continue;
        if (indexOf(low, toLowerCase(term)) >= 0) return true;
    }
    return false;
}

function trimStr(s) {
    t = replace(s, "^[ \t]+", "");
    t = replace(t, "[ \t]+$", "");
    return t;
}

function closeIfOpen(title) {
    if (title == "") return;
    if (isOpen(title)) { selectWindow(title); close(); }
}
