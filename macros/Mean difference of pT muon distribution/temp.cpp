

//---Libraries
#include <TFile.h>
#include <TDirectory.h>
#include <TTree.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TString.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TMath.h>
#include <TLorentzVector.h>
#include <TChain.h>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cstdio>
#include <string>
#include <cstring>
#include <vector>
#include <cmath>
#include <TVector2.h>
#include <algorithm>
#include "../../headers/basicFormatting.h"


using namespace std;


//---Macro settings
std::string plot_extension = ".png"; // ".png" for regular development and ".pdf" for final quality plots
std::string BasePath = "/home/lucas/Documents/CMS/z_boson_analysis/"; //IFT
//std::string BasePath = "/home/lucasdoriac/z_boson_analysis/data/"; //Home


//Good selection threshold values
const double maxZvtx = 15.0;

const double minZ_Mass = 60.;
const double maxZ_Mass = 120.;
const double RapidityCutValue = 2.4;

const double EtaCutValue = 2.4;
const double ptCutValue = 20.;


// ##############################################################################
// ##############################################################################


//---Enumerates
enum class SampleType {
    Data,
    MC
};

enum class CollisionSystem {
    ppRef,
    PbPb
};

//---Structs
struct Dataset {
    std::string name;
    SampleType type;
    CollisionSystem system;
    int year;
    std::string treeName;
    std::string filePattern;
    std::string basePath;

    bool hasCentrality;//Or maybe is AA
    bool applyTrigger;
    ULong64_t triggerBit;
};

Dataset datasets[] = {
    
    {
        "ppRef2024_Data",
        SampleType::Data,
        CollisionSystem::ppRef,
        2024,
        "hionia/DimuonTree",
        "HighPtMuons_HLTL2SingleMu_ppRef2024.root",
        BasePath + "Data/ppRef2024/",
        false,
        false,
        0ULL
    },
    
    {
        "PbPb2023_Data",
        SampleType::Data,
        CollisionSystem::PbPb,
        2023,
        "hionia/DimuonTree",
        "HighPtMuons_HLTL2SingleMu_PbPb2023.root",
        BasePath + "Data/PbPb2023/",
        true,
        true,
        1ULL << 6 //'HLT_HIL2SingleMu7_v'
    },

    {
        "PbPb2024_Data",
        SampleType::Data,
        CollisionSystem::PbPb,
        2024,
        "hionia/DimuonTree",
        "HighPtMuons_HLTL2SingleMu_PbPb2024Data.root",
        BasePath + "Data/PbPb2024/",
        true,
        true,
        1ULL << 7 //'HLT_HIL2SingleMu12_v'
    },

    {
        "PbPb2025_Data",
        SampleType::Data,
        CollisionSystem::PbPb,
        2025,
        "hionia/DimuonTree",
        "HighPtMuon_PbPb2025Data.root",
        BasePath + "Data/PbPb2025/",
        true,
        true,
        1ULL << 7 //'HLT_HIL2SingleMu12_v'
    },

    {
        "PbPb2026_Data",
        SampleType::Data,
        CollisionSystem::PbPb,
        2026,
        "hionia/DimuonTree",
        "HighPtMuon_PbPb2026Data.root",
        BasePath + "Data/PbPb2026/",
        true,
        true,
        1ULL << 7 //'HLT_HIL2SingleMu12_v'
    },

    {
        "PbPb2024_MC",
        SampleType::MC,
        CollisionSystem::PbPb,
        2024,
        "hionia/myTree",
        "Oniatree_PowhegZtoMuMu_PbPb2024_*.root",
        BasePath + "MC/PbPb2024/DYto2Mu_MLL-50_TuneCP5_5p36TeV_powheg-pythia8/PowhegEmbedded_March9/260309_143939/0000/",
        false,
        false,
        0ULL
    },

    {
        "ppRef2024_MC",
        SampleType::MC,
        CollisionSystem::ppRef,
        2024,
        "hionia/myTree",
        "Oniatree_PowhegZtoMuMu_ppRef2024_*.root",
        BasePath + "MC/ppRef2024/DYToMuMu_M-50_TuneCP5_5p36TeV_powheg-pythia8/Powheg_ppRefPileup_March20/260320_125046/0000/",
        false,
        false,
        0ULL
    }
};


//Set of centrality bins for PbPb2024 data. We can decide to change the centrality bins later if we want to.
std::vector<std::pair<double, double>> CentralitySet = {
    {0., 10.},
    {10., 20.},
    {20., 30.},
    {30., 100.},
    {0., 100.}
};

//Other centrality bin sets in case we want to study:
/*std::vector<std::pair<double, double>> CentralitySet = {
    {0., 10.},
    {10., 30.},
    {30., 50.},
    {50., 100.},
    {0., 100.}
};*/


//Global variable for the ppRef pT difference:
double ppRefMeanPtDiff = 0.0;
double ppRefMeanPtDiffError = 0.0;


//Struct to hold muon pT distribution statistics.
struct MuonPtDistributionStatistics {//Later we need to add skewness and kurtosis measurement error.
    size_t N;
    double mean;
    double meanError;
    double variance;
    double skewness;
    double kurtosis;
};


//Struct to store final results
struct FinalResults {
    int year;

    int lowCent;
    int highCent;

    MuonPtDistributionStatistics MuPlStats;
    MuonPtDistributionStatistics MuMiStats;

    double meanPtDiff;
    double meanPtDiffError;
};


//Goes over the TTree, store the muon pT values in a vector and calculate statistics from it.
void CalculateMeanPtDifference(const Dataset& dataset, double lowCent, double highCent, std::ofstream& outputFile);

std::pair<double, double> GetMean(const std::vector<double>& MuPl_values, const std::vector<double>& MuMi_values);
MuonPtDistributionStatistics GetStatistics(const std::vector<double>& values, double mean);

void WriteYearResultsToFile();


//---Main function()
void temp(){

    gROOT->SetBatch(kTRUE);

    //Output file to store the results of the mean pT difference calculations.
    ofstream outputFile("MeanPtDifferenceResults.txt");
    if(!outputFile.is_open()){//Just to protect against any issues with file opening.
        cerr << "Error opening output file!" << endl;
        return;
    }
    //Write header to output file.
    outputFile << "============================================================\n";
    outputFile << "              MEAN PT DIFFERENCE RESULTS\n";
    outputFile << "============================================================\n\n";
    outputFile << fixed << setprecision(8);


    //Calculate mean pT difference for ppRef2024 dataset. This will be used as a reference for the PbPb datasets.
    CalculateMeanPtDifference(datasets[0], 0., 100., outputFile); //ppRef2024 dataset
    

    //Now for the PbPb datasets.
    for(int year = 1; year <= 4; ++year){//Start processing the PbPb datasets for each year and centrality bin.

        /*
        dataset[1] = PbPb2023_Data
        dataset[2] = PbPb2024_Data
        dataset[3] = PbPb2025_Data
        dataset[4] = PbPb2026_Data
        */

        for(const auto& cBin : CentralitySet){//Loop over centrality bins for that particular year.

            std::cout << "\n\n==== PbPb " << year+2022 << " dataset ====\n" 
            << "> Centrality bin: " << cBin.first << "-" << cBin.second << "%"
            << std::endl;

            CalculateMeanPtDifference(datasets[year], cBin.first, cBin.second, outputFile);
        }

    }//End of PbPb dataset loop.


    outputFile.close();
}


void CalculateMeanPtDifference(const Dataset& dataset, double lowCent, double highCent, std::ofstream& outputFile) {

    // Load root file.
    std::string fullPath = dataset.basePath + dataset.filePattern;

    TChain *chain = new TChain(dataset.treeName.c_str());
    chain->Add(fullPath.c_str());

    std::cout << "\n> Number of files added to TChain = " << chain->GetListOfFiles()->GetEntries() << "\n" << std::endl;
    std::cout << "> Opening files " << fullPath << "\n" << std::endl;
    std::cout << "> Running function " << __func__ << " on " << dataset.name << "\n" << std::endl;
    
    //Total number of events on Tree.
    Long64_t nEvents = chain->GetEntries();

    const int MAX_DIMUON = 1000;
    const int MAX_MUON   = 1000;

    //For now, writing ONLY branches that are relevant to the observable we want to measure.

    //Event-level variables
    Int_t Centrality;
    Float_t zVtx;

    chain->SetBranchAddress("zVtx", &zVtx);

    if(dataset.hasCentrality) {//Only for PbPb systems.
        chain->SetBranchAddress("Centrality", &Centrality);
    }

    //Dimuon-level variables
    Short_t Reco_Dimuon_size;

    Short_t Reco_Dimuon_sign[MAX_DIMUON];
    Short_t Reco_Dimuon_muonPlusIndex[MAX_DIMUON];
    Short_t Reco_Dimuon_muonMinusIndex[MAX_DIMUON];

    ULong64_t Reco_Dimuon_trig[MAX_DIMUON];
    Float_t Reco_Dimuon_vtxProb[MAX_DIMUON];

    std::vector<float>* Reco_Dimuon_pt = nullptr;
    std::vector<float>* Reco_Dimuon_eta = nullptr;
    std::vector<float>* Reco_Dimuon_rapidity = nullptr;
    std::vector<float>* Reco_Dimuon_phi = nullptr;
    std::vector<float>* Reco_Dimuon_invMass = nullptr;

    std::vector<float>* Reco_Dimuon_muonPtDiff = nullptr;
    std::vector<float>* Reco_Dimuon_muonPtRelDiff = nullptr;

    chain->SetBranchAddress("Reco_Dimuon_size", &Reco_Dimuon_size);

    chain->SetBranchAddress("Reco_Dimuon_sign", Reco_Dimuon_sign);
    chain->SetBranchAddress("Reco_Dimuon_muonPlusIndex", Reco_Dimuon_muonPlusIndex);
    chain->SetBranchAddress("Reco_Dimuon_muonMinusIndex", Reco_Dimuon_muonMinusIndex);

    chain->SetBranchAddress("Reco_Dimuon_trig", Reco_Dimuon_trig);
    chain->SetBranchAddress("Reco_Dimuon_vtxProb", Reco_Dimuon_vtxProb);

    chain->SetBranchAddress("Reco_Dimuon_pt", &Reco_Dimuon_pt);
    chain->SetBranchAddress("Reco_Dimuon_eta", &Reco_Dimuon_eta);
    chain->SetBranchAddress("Reco_Dimuon_rapidity", &Reco_Dimuon_rapidity);
    chain->SetBranchAddress("Reco_Dimuon_phi", &Reco_Dimuon_phi);
    chain->SetBranchAddress("Reco_Dimuon_invMass", &Reco_Dimuon_invMass);

    chain->SetBranchAddress("Reco_Dimuon_muonPtDiff", &Reco_Dimuon_muonPtDiff);
    chain->SetBranchAddress("Reco_Dimuon_muonPtRelDiff", &Reco_Dimuon_muonPtRelDiff);

    //Muon-level variables
    Short_t Reco_Muon_size;

    std::vector<float>* Reco_Muon_pt = nullptr;
    //std::vector<float>* Reco_Muon_ptErrTrk = nullptr; //I think we need to study this branch further.
    std::vector<float>* Reco_Muon_eta = nullptr;
    std::vector<float>* Reco_Muon_phi = nullptr;
    std::vector<float>* Reco_Muon_mass = nullptr;

    ULong64_t Reco_Muon_trig[MAX_MUON];
    Bool_t Reco_Muon_isTightCutBased[MAX_MUON];
    
    chain->SetBranchAddress("Reco_Muon_size", &Reco_Muon_size);

    chain->SetBranchAddress("Reco_Muon_pt", &Reco_Muon_pt);
    //chain->SetBranchAddress("Reco_Muon_ptErrTrk", &Reco_Muon_ptErrTrk);
    chain->SetBranchAddress("Reco_Muon_eta", &Reco_Muon_eta);
    chain->SetBranchAddress("Reco_Muon_phi", &Reco_Muon_phi);
    chain->SetBranchAddress("Reco_Muon_mass", &Reco_Muon_mass);

    chain->SetBranchAddress("Reco_Muon_trig", Reco_Muon_trig);
    chain->SetBranchAddress("Reco_Muon_isTightCutBased", Reco_Muon_isTightCutBased);


    //dN/dpT histograms for MuPl and MuMi.
    TH1D* h_MuPl = new TH1D("h_MuPl", "Muon Plus pT; pT [GeV]; Entries", 200, 0., 200.);
    TH1D* h_MuMi = new TH1D("h_MuMi", "Muon Minus pT; pT [GeV]; Entries", 200, 0., 200.);

    //Vectors to store pT values for mean calculation.
    std::vector<double> MuPl_pT_values;
    std::vector<double> MuMi_pT_values;


    //Muon-level selection variables
    double ptplus, ptminus;
    double etaplus, etaminus;
    bool MuPlIsTight;
    bool MuMiIsTight;
    
    //Centrality interval passed as argument to the function.
    double minCentrality = 2.*lowCent;
    double maxCentrality = 2.*highCent;
    //


    for(Long64_t i = 0; i < nEvents; ++i){//Loop through all EVENTS in the CHAIN.

        chain->GetEntry(i); //Get event i.

        //Good event selection
        bool goodVertex = (std::abs(zVtx) < maxZvtx);
        bool goodCent = true;

        if (dataset.hasCentrality) {
            goodCent = (Centrality >= minCentrality && Centrality < maxCentrality);
        }

        if (!goodVertex) continue;
        if (!goodCent) continue;

        for(Short_t j = 0; j < Reco_Dimuon_size; ++j){ //Loop through all reco dimuon candidates of event i.
            
            //Good Z selection
            bool goodMass = (Reco_Dimuon_invMass->at(j) > minZ_Mass && Reco_Dimuon_invMass->at(j) < maxZ_Mass);
            bool goodRapidity = (std::abs(Reco_Dimuon_rapidity->at(j)) < RapidityCutValue);
            bool goodCharge = (Reco_Dimuon_sign[j] == 0); //Opposite sign muons.
            bool goodVtxProb = (Reco_Dimuon_vtxProb[j] > 0.001); //Vertex probability cut of .1% for dimuon candidates.
            bool isTriggerMatched = true;

                if (dataset.applyTrigger) {
                    //**At least** one of the daughter muons must be matched to the trigger.
                    isTriggerMatched = (Reco_Dimuon_trig[j] & dataset.triggerBit);//Corresponding triggerBit to that dataset.
                }

            if (!goodMass) continue;
            if (!goodRapidity) continue;
            if (!goodCharge) continue;
            if (!goodVtxProb) continue;
            if (!isTriggerMatched) continue;

            //Good muon selection
            Short_t muonPlusIndex = Reco_Dimuon_muonPlusIndex[j]; //Index of antimuon in the reco muon arrays.
            Short_t muonMinusIndex = Reco_Dimuon_muonMinusIndex[j]; //Index of corresponding muon in the reco muon arrays.

            ptplus = Reco_Muon_pt->at(muonPlusIndex); //pT of antimuon.
            ptminus = Reco_Muon_pt->at(muonMinusIndex); //pT of corresponding muon.
            etaplus = Reco_Muon_eta->at(muonPlusIndex); //Pseudorapidity of antimuon.
            etaminus = Reco_Muon_eta->at(muonMinusIndex); //Pseudorapidity of corresponding muon.
            MuPlIsTight = Reco_Muon_isTightCutBased[muonPlusIndex];
            MuMiIsTight = Reco_Muon_isTightCutBased[muonMinusIndex];
            
            bool goodMuPl = (ptplus > ptCutValue && ptplus < 200.)
                            && (std::abs(etaplus) < EtaCutValue)
                            && (MuPlIsTight);

            bool goodMuMi = (ptminus > ptCutValue && ptminus < 200.)
                            && (std::abs(etaminus) < EtaCutValue)
                            && (MuMiIsTight);

            if (!goodMuPl || !goodMuMi) continue;
            //End of good selection for dimuon candidate j of event i.
            
            //Fill each histogram with respective muon pT.
            //Later i'll want to save these histograms to a ROOT file.
            h_MuPl->Fill(ptplus);
            h_MuMi->Fill(ptminus);

            //Fill vectors with pT values for mean calculation.
            MuPl_pT_values.push_back(ptplus);
            MuMi_pT_values.push_back(ptminus);

        }//End of dimuon candidate loop.


        //Track progress of event loop.
        Long64_t progressStep = std::max<Long64_t>(1, nEvents / 100);
        if (i % progressStep == 0){

            int percent = static_cast<int>(100.0 * i / nEvents+0.5);

            std::cout << "\r"
                      << percent
                      << "% complete..."
                      << std::flush;
        }

    }//Exiting event-by-event loop.

    //Print n of dimuons for this centrality bin
    std::cout << "\n> Number of dimuons in centrality bin " << lowCent << "-" << highCent << "%: " << h_MuPl->GetEntries() << std::endl;

    //Calculate mean pT and errors from the vectors created on the event loop.
    /*double meanPtPlus = 0.0;
    double meanPtMinus = 0.0;
    size_t nMuPl = MuPl_pT_values.size();
    size_t nMuMi = MuMi_pT_values.size();
        
    if(nMuPl != nMuMi || nMuPl <= 0 || nMuMi <= 0){//Reality check: the number of MuPl and MuMi entries should be the same and greater than zero.
        std::cerr << "Error: Number of MuPl and MuMi entries do not match or are non-positive." << std::endl;
        std::cerr << "Error: Number of MuPl: " << nMuPl << ", Number of MuMi: " << nMuMi << std::endl;
        return;
    }

    for(const auto& pt : MuPl_pT_values) meanPtPlus += pt;
    for(const auto& pt : MuMi_pT_values) meanPtMinus += pt;

    //Calculate the mean of each distribution.
    meanPtPlus /= nMuPl;
    meanPtMinus /= nMuMi;
    //---*/
    auto [meanPtPlus, meanPtMinus] = GetMean(MuPl_pT_values, MuMi_pT_values);


    //With the mean values we can calculate any other statistics we want.
    MuonPtDistributionStatistics MuPlStats = GetStatistics(MuPl_pT_values, meanPtPlus);
    MuonPtDistributionStatistics MuMiStats = GetStatistics(MuMi_pT_values, meanPtMinus);
    
    if(dataset.system == CollisionSystem::ppRef){
    
        ppRefMeanPtDiff = meanPtPlus - meanPtMinus;
        ppRefMeanPtDiffError = std::sqrt(std::pow(MuPlStats.meanError, 2) + std::pow(MuMiStats.meanError, 2));

        // Write results to TXT file.
        outputFile << "------------------------------------------------------------\n";
        outputFile << "Dataset: " << dataset.name << "\n";
        outputFile << "Year: " << dataset.year << "\n";
        //outputFile << "Trigger applied: " << (dataset.applyTrigger ? "Yes" : "No") << "\n";
        outputFile << "Number of dimuons in this cBin = " << MuPlStats.N << std::endl;

        outputFile << "MUON PLUS:\n";
        outputFile << "  Mean pT           = " << MuPlStats.mean << " GeV\n";
        outputFile << "  Mean error        = " << MuPlStats.meanError << " GeV\n";
        outputFile << "  Variance          = " << MuPlStats.variance << "\n";
        outputFile << "  Skewness          = " << MuPlStats.skewness << "\n";
        outputFile << "  Kurtosis          = " << MuPlStats.kurtosis << "\n\n";

        outputFile << "MUON MINUS:\n";
        outputFile << "  Mean pT           = " << MuMiStats.mean << " GeV\n";
        outputFile << "  Mean error        = " << MuMiStats.meanError << " GeV\n";
        outputFile << "  Variance          = " << MuMiStats.variance << "\n";
        outputFile << "  Skewness          = " << MuMiStats.skewness << "\n";
        outputFile << "  Kurtosis          = " << MuMiStats.kurtosis << "\n\n";

        outputFile << "MEAN PT DIFFERENCE:\n";
        outputFile << "  Delta Mean pT     = " << ppRefMeanPtDiff << " GeV\n";
        outputFile << "  Statistical error = " << ppRefMeanPtDiffError << " GeV\n";

        outputFile << "------------------------------------------------------------\n\n";
        outputFile.flush();
    
        delete h_MuPl;
        delete h_MuMi;
        delete chain;
        return;
    }

    
    if(dataset.system == CollisionSystem::PbPb){

        double meanPtDiff = meanPtPlus - meanPtMinus;
        double meanPtDiffError = std::sqrt(std::pow(MuPlStats.meanError, 2) + std::pow(MuMiStats.meanError, 2));

        double deltaMeanPtDiff = meanPtDiff - ppRefMeanPtDiff;
        double deltaMeanPtDiffError = std::sqrt(std::pow(meanPtDiffError, 2) + std::pow(ppRefMeanPtDiffError, 2));

        // Write results to TXT file.
        outputFile << "------------------------------------------------------------\n";
        outputFile << "Dataset: " << dataset.name << "\n";
        outputFile << "Year: " << dataset.year << "\n";
        //outputFile << "Trigger applied: " << (dataset.applyTrigger ? "Yes" : "No") << "\n";
        outputFile << "Centrality: " << static_cast<int>(lowCent) << " - " << static_cast<int>(highCent) << " %\n\n";
        outputFile << "Number of dimuons in this cBin = " << MuPlStats.N << std::endl;

        outputFile << "MUON PLUS:\n";
        outputFile << "  Mean pT           = " << MuPlStats.mean << " GeV\n";
        outputFile << "  Mean error        = " << MuPlStats.meanError << " GeV\n";
        outputFile << "  Variance          = " << MuPlStats.variance << "\n";
        outputFile << "  Skewness          = " << MuPlStats.skewness << "\n";
        outputFile << "  Kurtosis          = " << MuPlStats.kurtosis << "\n\n";

        outputFile << "MUON MINUS:\n";
        outputFile << "  Mean pT           = " << MuMiStats.mean << " GeV\n";
        outputFile << "  Mean error        = " << MuMiStats.meanError << " GeV\n";
        outputFile << "  Variance          = " << MuMiStats.variance << "\n";
        outputFile << "  Skewness          = " << MuMiStats.skewness << "\n";
        outputFile << "  Kurtosis          = " << MuMiStats.kurtosis << "\n\n";

        outputFile << "MEAN PT DIFFERENCE:\n";
        outputFile << "  Delta Mean pT     = " << meanPtDiff << " GeV\n";
        outputFile << "  Statistical error = " << meanPtDiffError << " GeV\n";

        outputFile << "MEAN PT DIFFERENCE RELATIVE TO ppRef2024:\n";
        outputFile << "  Delta Mean pT     = " << deltaMeanPtDiff << " GeV\n";
        outputFile << "  Statistical error = " << deltaMeanPtDiffError << " GeV\n";

        outputFile << "------------------------------------------------------------\n\n";
        outputFile.flush();


        delete h_MuPl;
        delete h_MuMi;
        delete chain;
        return;
    }

}

std::pair<double, double> GetMean(const std::vector<double>& MuPl_pT_values, const std::vector<double>& MuMi_pT_values){

    //Calculate mean pT and errors from the vectors created on the event loop.
    double meanPtPlus = 0.0;
    double meanPtMinus = 0.0;
    size_t nMuPl = MuPl_pT_values.size();
    size_t nMuMi = MuMi_pT_values.size();
        
    if(nMuPl != nMuMi || nMuPl <= 0 || nMuMi <= 0){//Reality check: the number of MuPl and MuMi entries should be the same and greater than zero.
        std::cerr << "Error: Number of MuPl and MuMi entries do not match or are non-positive." << std::endl;
        std::cerr << "Error: Number of MuPl: " << nMuPl << ", Number of MuMi: " << nMuMi << std::endl;
        return {0.0, 0.0};
    }

    for(const auto& pt : MuPl_pT_values) meanPtPlus += pt;
    for(const auto& pt : MuMi_pT_values) meanPtMinus += pt;

    //Calculate the mean of each distribution.
    meanPtPlus /= nMuPl;
    meanPtMinus /= nMuMi;

    return{meanPtPlus, meanPtMinus};
}

MuonPtDistributionStatistics GetStatistics(const std::vector<double>& values, double mean) {

    //Calculates all statistics of interest for the given vector of pT values and the mean.
    //Returns a MuonPtDistributionStatistics struct with the results.

    MuonPtDistributionStatistics stats{};

    const size_t N = values.size();
    stats.N = N;

    //Already calculated mean.
    stats.mean = mean;

    //Accumulators for the central moments.
    double M2 = 0.0;
    double M3 = 0.0;
    double M4 = 0.0;

    //Calculate moments 'accumulators'.
    for (const auto& x : values) {

        double delta = x - mean;

        M2 += delta * delta;
        M3 += delta * delta * delta;
        M4 += delta * delta * delta * delta;
    }

    // Calculate population central moments.
    double mu2 = M2 / N;
    double mu3 = M3 / N;
    double mu4 = M4 / N;

    // Variance (AMOSTRAL).
    stats.variance = M2 / (N - 1);

    // Statistical uncertainty of the mean.
    stats.meanError = std::sqrt(stats.variance / N);

    // Skewness and kurtosis.
    if (mu2 > 0.0) {
        stats.skewness = mu3 / std::pow(mu2, 1.5);
        stats.kurtosis = mu4 / (mu2 * mu2);
    }
    else {
        stats.skewness = 0.0;
        stats.kurtosis = 0.0;
        std::cerr << "Warning: Variance is zero, cannot compute skewness and kurtosis." << std::endl;
    }

    return stats;
}


void WriteYearResultsToFile(const Dataset& dataset, double lowCent, double highCent, std::ofstream& outputFile) {

    //Write the results of each year to a separate file.

    // Write results to TXT file.
    outputFile << "------------------------------------------------------------\n";
    outputFile << "Dataset: " << dataset.name << "\n";
    outputFile << "Year: " << dataset.year << "\n";
    //outputFile << "Trigger applied: " << (dataset.applyTrigger ? "Yes" : "No") << "\n";
    outputFile << "Centrality: " << static_cast<int>(lowCent) << " - " << static_cast<int>(highCent) << " %\n";
    outputFile << "Number of dimuons in this cBin = " << MuPlStats.N << "\n\n";

    outputFile << "MUON PLUS:\n";
    outputFile << "  Mean pT           = " << MuPlStats.mean << " GeV\n";
    outputFile << "  Mean error        = " << MuPlStats.meanError << " GeV\n";
    outputFile << "  Variance          = " << MuPlStats.variance << "\n";
    outputFile << "  Skewness          = " << MuPlStats.skewness << "\n";
    outputFile << "  Kurtosis          = " << MuPlStats.kurtosis << "\n\n";

    outputFile << "MUON MINUS:\n";
    outputFile << "  Mean pT           = " << MuMiStats.mean << " GeV\n";
    outputFile << "  Mean error        = " << MuMiStats.meanError << " GeV\n";
    outputFile << "  Variance          = " << MuMiStats.variance << "\n";
    outputFile << "  Skewness          = " << MuMiStats.skewness << "\n";
    outputFile << "  Kurtosis          = " << MuMiStats.kurtosis << "\n\n";

    outputFile << "MEAN PT DIFFERENCE:\n";
    outputFile << "  Delta Mean pT     = " << ppRefMeanPtDiff << " GeV\n";
    outputFile << "  Statistical error = " << ppRefMeanPtDiffError << " GeV\n";

    outputFile << "------------------------------------------------------------\n\n";
    outputFile.flush();
}