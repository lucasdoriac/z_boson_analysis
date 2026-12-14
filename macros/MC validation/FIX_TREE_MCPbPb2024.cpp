/*
Let's fix the PbPb2025 data TTree.
The centrality branch from the TTree is wrong. So i'll create a new branch called centrality_fixed and fill it with the correct values.
The centrality_fixed values will be calculated from the SumET_HF using the 2025 calibration table.
Tables available at: https://twiki.cern.ch/twiki/bin/view/CMSPublic/SWGuideHeavyIonCentrality#Nominal_data_AN2
*/
#include <TFile.h>
#include <TDirectory.h>
#include <TTree.h>
#include <TBranch.h>
#include <iostream>
#include <string>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TList.h>
#include <TString.h>

//Location of root file.
//std::string PathToROOTFile = "/home/lucas/Documents/CMS/z_boson_analysis/Data/PbPb2025/HighPtMuon_PbPb2025Data.root"; //IFT

std::string InputDirectory =
    "/home/lucas/Documents/CMS/z_boson_analysis/MC/PbPb2024/"
    "DYto2Mu_MLL-50_TuneCP5_5p36TeV_powheg-pythia8/"
    "PowhegEmbedded_March9/260309_143939/0000/";

std::string OutputDirectory =
    "/home/lucas/Documents/CMS/z_boson_analysis/MC/PbPb2024/Fixed/";

// Bin edges: paste the table for your year and variation from the sections above.
//MC 2024 (Official Hydjet Tune CELLO)
//hiHF (HFtower) based cuts are:
const Int_t nBins = 200;
const Double_t binTable[nBins+1] = {0, 16.898, 18.3909, 19.6269, 20.798, 21.9125, 23.0309, 24.1594, 25.3303, 26.5338, 27.7742, 29.0318, 30.3436, 31.6935, 33.0774,
34.5407, 36.0719, 37.653, 39.2999, 40.9844, 42.8255, 44.6506, 46.6126, 48.6082, 50.7333, 52.927, 55.2092, 57.6747, 60.1069,
62.737, 65.4337, 68.2563, 71.2044, 74.1979, 77.3579, 80.6242, 83.9901, 87.5393, 91.1475, 94.8691, 98.8445, 102.866, 
107.112, 111.636, 116.179, 120.731, 125.588, 130.72, 135.932, 141.494, 147.087, 152.882, 158.785, 165.011, 171.434, 
178.186, 185.12, 192.335, 199.77, 207.423, 215.203, 223.345, 231.513, 240.088, 248.658, 257.554, 266.888, 276.645, 
286.371, 296.507, 306.816, 317.579, 328.475, 339.927, 351.317, 363.072, 375.143, 387.72, 400.344, 413.264, 426.57, 
440.384, 454.497, 468.854, 483.587, 498.611, 513.929, 529.476, 545.474, 561.91, 578.494, 595.151, 612.567, 630.454, 
649.008, 667.907, 686.944, 705.956, 725.399, 744.993, 765.404, 786.735, 808.258, 829.271, 851.6, 873.966, 897.436, 
921.039, 945.214, 968.892, 992.9, 1017.76, 1042.54, 1068.21, 1095.27, 1122.56, 1149.51, 1177.42, 1206.51, 1235.22, 
1265.03, 1294.41, 1325.21, 1356.2, 1388.08, 1420.29, 1452.69, 1485.15, 1519.28, 1553.52, 1587.83, 1623.44, 1659.09, 
1695.44, 1731.89, 1769.16, 1807.73, 1846.5, 1885.75, 1926.43, 1966.65, 2008.15, 2051.16, 2093.56, 2137.22, 2181.33, 
2226.41, 2272.33, 2319.4, 2365.91, 2413.89, 2462.46, 2512.65, 2562.93, 2613.66, 2664.07, 2717.34, 2771.1, 2826.11, 
2882.63, 2938.66, 2994.86, 3053.58, 3113.68, 3175.03, 3235.12, 3296.31, 3359.31, 3423.63, 3488.76, 3554.78, 3622.58, 
3690.72, 3759.29, 3830.27, 3902.45, 3978.67, 4054.04, 4129.69, 4208.7, 4286.74, 4370.19, 4453.93, 4537.45, 4621.13, 
4708.09, 4796.59, 4886.12, 4977.63, 5071.97, 5170.3, 5269.62, 5372.84, 5476.09, 5582.12, 5688.19, 5803.25, 5924.44, 
6060.33, 6237.42, 7209.52};


Int_t getHiBinFromhiHF(const Double_t hiHF);
void FixTREE();


void FIX_TREE_MCPbPb2024(){

    FixTREE();
}


/*void FixTREE(){

    TFile* rootFile = new TFile(PathToROOTFile.c_str(), "READ");
    TFile* outputFile = new TFile("Fixed_Tree_PbPb2025.root", "RECREATE");

    TTree* OldTree = (TTree*)rootFile->Get("hionia/DimuonTree");

    //Copy all branches except the centrality branch to a new tree.
    OldTree->SetBranchStatus("*", 1);
    OldTree->SetBranchStatus("Centrality", 0);

    TDirectory* dir = outputFile->mkdir("hionia");
    dir->cd();

    //Clone the old tree, keeping only the active branches.
    TTree* newTree = OldTree->CloneTree(-1, "fast");

    //Get the SumET_HF branch from the old tree.
    Float_t SumET_HF;
    OldTree->SetBranchAddress("SumET_HF", &SumET_HF);

    //Create branch for Centrality.
    Int_t Centrality = -1;
    TBranch* newBranch = newTree->Branch("Centrality", &Centrality, "Centrality/I");

    for(Long64_t i = 0; i < OldTree->GetEntries(); ++i){//Loop through all EVENTS in the TREE.

        OldTree->GetEntry(i); //Get event i.

        //Fill centrality according to the CentTable.
        Centrality = getHiBinFromhiHF(SumET_HF);//Returns a value between 0 and 199.
        newBranch->Fill();
    }//Exiting event-by-event loop.

    std::cout
    << "Old tree: " << OldTree->GetEntries() << '\n'
    << "New tree: " << newTree->GetEntries() << '\n'
    << "New Centrality: " << newBranch->GetEntries() << '\n';

    newTree->Write();

    outputFile->Close();
    rootFile->Close();

    delete outputFile;
    delete rootFile;

}*/

void FixTREE() {

    // Create output directory if it does not exist.
    gSystem->mkdir(OutputDirectory.c_str(), true);

    // Get list of files in input directory.
    TSystemDirectory inputDir("inputDir", InputDirectory.c_str());

    TList* files = inputDir.GetListOfFiles();

    if (!files) {
        std::cerr << "Could not retrieve input file list." << std::endl;
        return;
    }

    TIter next(files);
    TSystemFile* file;

    int nProcessed = 0;
    int nSkipped = 0;

    while ((file = (TSystemFile*)next())) {

        TString fileName = file->GetName();

        // Ignore directories.
        if (file->IsDirectory()) continue;

        // Select only the desired ROOT files.
        if (!fileName.BeginsWith("Oniatree_PowhegZtoMuMu_PbPb2024_"))
            continue;

        if (!fileName.EndsWith(".root"))
            continue;

        std::string inputPath =
            InputDirectory + fileName.Data();

        std::string outputPath =
            OutputDirectory + "Fixed_" + fileName.Data();

        std::cout << "\n========================================\n";
        std::cout << "Processing: " << fileName << std::endl;

        // Open input file.
        TFile* rootFile = TFile::Open(inputPath.c_str(), "READ");

        if (!rootFile || rootFile->IsZombie()) {
            std::cerr << "Could not open input file!" << std::endl;
            delete rootFile;
            ++nSkipped;
            continue;
        }

        // Get input tree.
        TTree* oldTree = (TTree*)rootFile->Get("hionia/myTree");

        if (!oldTree) {
            std::cerr << "Could not find hionia/myTree!" << std::endl;
            rootFile->Close();
            delete rootFile;
            ++nSkipped;
            continue;
        }

        // Check SumET_HF branch.
        if (!oldTree->GetBranch("SumET_HF")) {
            std::cerr << "SumET_HF branch not found!" << std::endl;
            rootFile->Close();
            delete rootFile;
            ++nSkipped;
            continue;
        }

        //Copy all branches except the centrality branch to a new tree.
        oldTree->SetBranchStatus("*", 1);
        oldTree->SetBranchStatus("Centrality", 0);
        oldTree->SetBranchStatus("centrality_fixed", 0);

        // Read SumET_HF.
        Float_t SumET_HF;
        oldTree->SetBranchAddress("SumET_HF", &SumET_HF);

        // Create output file.
        TFile* outputFile = TFile::Open(outputPath.c_str(), "RECREATE");

        // Create output directory.
        TDirectory* dir = outputFile->mkdir("hionia");
        dir->cd();

        // Clone original tree.
        TTree* newTree = oldTree->CloneTree(-1, "fast");

        //Create branch for Centrality.
        Int_t Centrality = -1;
        TBranch* newBranch = newTree->Branch("Centrality", &Centrality, "Centrality/I");

        Long64_t nEvents = oldTree->GetEntries();

        for(Long64_t i = 0; i < oldTree->GetEntries(); ++i){//Loop through all EVENTS in the TREE.

            oldTree->GetEntry(i); //Get event i.

            //Fill centrality according to the CentTable.
            Centrality = getHiBinFromhiHF(SumET_HF);//Returns a value between 0 and 199.
            newBranch->Fill();
        }//Exiting event-by-event loop.

        // Check consistency.
        std::cout
            << "Original entries: " << nEvents << '\n'
            << "New tree entries: " << newTree->GetEntries() << '\n'
            << "New branch entries: " << newBranch->GetEntries()
            << std::endl;

        // Write output tree.
        newTree->Write();

        outputFile->Close();
        rootFile->Close();

        delete outputFile;
        delete rootFile;

        ++nProcessed;
    }

    std::cout << "\n========================================\n";
    std::cout << "Processing completed!\n";
    std::cout << "Files processed: " << nProcessed << '\n';
    std::cout << "Files skipped: " << nSkipped << '\n';
    std::cout << "========================================\n";

}


Int_t getHiBinFromhiHF(const Double_t hiHF){

    Int_t binPos = -1;

    for (int i = 0; i < nBins; ++i) {
        if (hiHF >= binTable[i] && hiHF < binTable[i+1]) {
            binPos = i;
            break;
        }
    }

    binPos = nBins - 1 - binPos;
    return (Int_t)(200*((Double_t)binPos)/((Double_t)nBins));
}
