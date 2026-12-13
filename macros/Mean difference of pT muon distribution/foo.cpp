/*
The problem i want to solve is that for every year i want to save the full statistics of the muon pT distributions for both positive and negative muons,
as well as the mean pT difference between them, for every centrality.

The full statistics for each individual muon pT distribution is stored in a struct.

We can make another struct to store the pT difference and its uncertainty.

The problem is that we can declare only one of such structs for each function call.

Idea: Suppose we have an object such as array[year][cBin].

Since the year is accessible to the function, we can do

array[year] = FinalResults results;

Then do something as array[year].push_back(results);
*/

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


//Struct to hold muon pT distribution statistics.
struct MuonPtDistributionStatistics {//Later we need to add skewness and kurtosis measurement error.
    size_t N;
    double mean;
    double meanError;
    double variance;
    double skewness;
    double kurtosis;
};


//Struct to store 'difference statistics' between muon plus and muon minus distributions.
struct PtDifferenceStruct{
    MuonPtDistributionStatistics MuPl_PtDistribution;
    MuonPtDistributionStatistics MuMi_PtDistribution;
    double meanPtDiff;
    double meanPtDiffError;
};

//We make the ppRef struct global:
PtDifferenceStruct ppRef_PtDifferenceStruct;

//Array of vectors to store the results for each year and centrality bin for PbPb dataset WITHOUT ppRef reference subtraction.
std::vector<PtDifferenceStruct> MeanPtDiff_ResultsArray[4];

//Final mean pt difference relative to ppRef sample.
std::vector<PtDifferenceStruct> MeanPtDiff_ResultsArray[4];


//---Function declarations
void CalculateMeanPtDifference(const Dataset& dataset, double lowCent, double highCent);
MuonPtDistributionStatistics GetStatistics(const std::vector<double>& values);
void WriteYearResultsToFile();
void MakePlot_MultiplePads();
void MakePlot_SinglePad();


//---main()
void foo(){

    gROOT->SetBatch(kTRUE);

    //Calculate mean pT difference for ppRef2024 dataset.
    CalculateMeanPtDifference(datasets[0], 0., 100.); //ppRef2024.
    
    //Start processing the PbPb datasets for each year and centrality bin.
    for(int year = 1; year <= 4; ++year){

        /*
        dataset[1] = PbPb2023_Data
        dataset[2] = PbPb2024_Data
        dataset[3] = PbPb2025_Data
        dataset[4] = PbPb2026_Data
        */

        //Loop over centrality bins for that particular year.
        for(const auto& cBin : CentralitySet){

            CalculateMeanPtDifference(datasets[year], cBin.first, cBin.second);
        }

    }//End of PbPb dataset loop.

    MakePlot_SinglePad();
    //MakePlot_MultiplePads();
    WriteYearResultsToFile();
}
//--


//---Function definitions
void CalculateMeanPtDifference(const Dataset& dataset, double lowCent, double highCent) {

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
    

    //Reality check: the number of MuPl and MuMi entries should be the same and greater than zero.
    int nMuPl = MuPl_pT_values.size();
    int nMuMi = MuMi_pT_values.size();
    if(nMuPl != nMuMi || nMuPl <= 0 || nMuMi <= 0){
        std::cerr << "Error: Number of MuPl and MuMi entries do not match or are non-positive." << std::endl;
        std::cerr << "Error: Number of MuPl: " << nMuPl << ", Number of MuMi: " << nMuMi << std::endl;
        return;
    }
   
    
    //The vectors now contain all the information about the pT distributions of both positive and negative muons FOR THIS CENTRALITY BIN.
    //Thus we can calculate the full statistics of the pT distributions with a user defined function:
    MuonPtDistributionStatistics MuPl_PtDistribution = GetStatistics(MuPl_pT_values);
    MuonPtDistributionStatistics MuMi_PtDistribution = GetStatistics(MuMi_pT_values);
    
    //Now all the information about the pT distribution of both positive and negative muons is stored in the structs MuPl_PtDistribution and MuMi_PtDistribution.
    //We merge it into a single struct that will contain all the information *for this centrality bin*.
    PtDifferenceStruct meanPtDiffStats;
    meanPtDiffStats.MuPl_PtDistribution = MuPl_PtDistribution;
    meanPtDiffStats.MuMi_PtDistribution = MuMi_PtDistribution;

    //Now we calculate the difference between the mean pT of the two distributions.
    meanPtDiffStats.meanPtDiff = MuPl_PtDistribution.mean - MuMi_PtDistribution.mean;

    //And the statistical uncertainty of the measurement of the mean pT difference.
    meanPtDiffStats.meanPtDiffError = std::sqrt(MuPl_PtDistribution.meanError * MuPl_PtDistribution.meanError + 
                                                MuMi_PtDistribution.meanError * MuMi_PtDistribution.meanError);
    //NOTICE THAT WE ARE SUPPOSING THAT THE MEASUREMENTS OF THE MEAN PT OF THE TWO DISTRIBUTIONS ARE INDEPENDENT,
    //THUS WE CAN USE THE STANDARD ERROR PROPAGATION FORMULA FOR INDEPENDENT VARIABLES.
    //This will need to be revised later.

    if(dataset.system == CollisionSystem::ppRef){
        ppRef_PtDifferenceStruct = meanPtDiffStats;
        delete h_MuPl;
        delete h_MuMi;
        delete chain;
        return;
    }

    else if(dataset.system == CollisionSystem::PbPb){
        MeanPtDiff_ResultsArray[dataset.year - 2023].push_back(meanPtDiffStats);
        delete h_MuPl;
        delete h_MuMi;
        delete chain;
        return;
    }

}


MuonPtDistributionStatistics GetStatistics(const std::vector<double>& values){

    //Calculates all statistics of interest for the given vector of pT values and the mean.
    //Returns a MuonPtDistributionStatistics struct with the results.
    MuonPtDistributionStatistics stats{};

    const size_t N = values.size();
    stats.N = N;

    //Calculate mean pT from the vectors created on the event loop.
    double mean = 0.0;
    for(const auto& pt : values) {
        mean += pt;
    }

    //Calculate the mean of the distribution.
    mean /= N;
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


void WriteYearResultsToFile(){

    // Output file to store the results.
    ofstream outputFile("MeanPtDiff_Results.txt");

    if (!outputFile.is_open()) {
        cerr << "Error opening output file!" << endl;
        return;
    }

    // Header
    outputFile << "============================================================\n";
    outputFile << "              MEAN PT DIFFERENCE RESULTS\n";
    outputFile << "============================================================\n\n";

    outputFile << fixed << setprecision(8);

    // Lambda function to write the statistics of a given dataset.
    auto WriteResults = [&](const PtDifferenceStruct& results,
                            const string& datasetName,
                            int year,
                            double lowCent,
                            double highCent) {

        outputFile << "------------------------------------------------------------\n";
        outputFile << "Dataset: " << datasetName << "\n";
        outputFile << "Year: " << year << "\n";
        outputFile << "Centrality: " << lowCent << "-" << highCent << "%\n";

        outputFile << "Number of dimuons = "
                   << results.MuPl_PtDistribution.N << "\n\n";

        outputFile << "MUON PLUS:\n";
        outputFile << "  Mean pT           = "
                   << results.MuPl_PtDistribution.mean << " GeV\n";
        outputFile << "  Mean error        = "
                   << results.MuPl_PtDistribution.meanError << " GeV\n";
        outputFile << "  Variance          = "
                   << results.MuPl_PtDistribution.variance << "\n";
        outputFile << "  Skewness          = "
                   << results.MuPl_PtDistribution.skewness << "\n";
        outputFile << "  Kurtosis          = "
                   << results.MuPl_PtDistribution.kurtosis << "\n\n";

        outputFile << "MUON MINUS:\n";
        outputFile << "  Mean pT           = "
                   << results.MuMi_PtDistribution.mean << " GeV\n";
        outputFile << "  Mean error        = "
                   << results.MuMi_PtDistribution.meanError << " GeV\n";
        outputFile << "  Variance          = "
                   << results.MuMi_PtDistribution.variance << "\n";
        outputFile << "  Skewness          = "
                   << results.MuMi_PtDistribution.skewness << "\n";
        outputFile << "  Kurtosis          = "
                   << results.MuMi_PtDistribution.kurtosis << "\n\n";

        outputFile << "MEAN PT DIFFERENCE:\n";
        outputFile << "  Delta Mean pT     = "
                   << results.meanPtDiff << " GeV\n";
        outputFile << "  Statistical error = "
                   << results.meanPtDiffError << " GeV\n\n";
    };


    // ==========================================================
    // ppRef2024 results
    // ==========================================================

    outputFile << "====================== ppRef RESULTS ======================\n\n";

    // Assuming ppRef has only one centrality bin: 0-100%.
    WriteResults(
        ppRef_PtDifferenceStruct,
        "ppRef2024_Data",
        2024,
        0.,
        100.
    );


    // ==========================================================
    // PbPb results
    // ==========================================================

    const int PbPbYears[] = {2023, 2024, 2025, 2026};

    for (size_t yearIndex = 0;
        yearIndex < 4;
        ++yearIndex) {

        outputFile << "\n\n############################################################\n";
        outputFile << "                    PbPb " << PbPbYears[yearIndex] << "\n";
        outputFile << "############################################################\n\n";

        for (size_t cBin = 0;
            cBin < MeanPtDiff_ResultsArray[yearIndex].size();
            ++cBin) {

            double lowCent = CentralitySet[cBin].first;
            double highCent = CentralitySet[cBin].second;

            WriteResults(
                MeanPtDiff_ResultsArray[yearIndex][cBin],
                "PbPb" + to_string(PbPbYears[yearIndex]) + "_Data",
                PbPbYears[yearIndex],
                lowCent,
                highCent
            );
        }
    }

    // ==========================================================
    // Combined PbPb results (2023-2026)
    // ==========================================================

    outputFile << "\n\n============================================================\n";
    outputFile << "             COMBINED PbPb RESULTS (2023-2026)\n";
    outputFile << "============================================================\n\n";

    for (size_t cBin = 0; cBin < CentralitySet.size(); ++cBin) {

        double lowCent = CentralitySet[cBin].first;
        double highCent = CentralitySet[cBin].second;

        size_t totalDimuons = 0;

        // Sum the number of dimuons across all four years.
        for (size_t yearIndex = 0; yearIndex < 4; ++yearIndex) {

            totalDimuons +=
                MeanPtDiff_ResultsArray[yearIndex][cBin]
                .MuPl_PtDistribution.N;
        }

        outputFile << "------------------------------------------------------------\n";
        outputFile << "Centrality: " << lowCent << "-" << highCent << "%\n";
        outputFile << "Total number of dimuons (2023-2026): "
                << totalDimuons << "\n\n";
    }

    outputFile << "\n============================================================\n";
    outputFile << "                    END OF RESULTS\n";
    outputFile << "============================================================\n";

    outputFile.flush();
    outputFile.close();

    cout << "Results successfully written to MeanPtDiff_Results.txt" << endl;
}


void MakePlot_SinglePad(){

    //Calculate difference relative to reference sample.



    const int nYears = 4;
    const int PbPbYears[nYears] = {2023, 2024, 2025, 2026};

    // Colors and marker styles for each year.
    const int colors[nYears] = {
        kRed + 1,
        kBlue + 1,
        kGreen + 2,
        kMagenta + 1
    };

    const int markerStyles[nYears] = {
        20, 21, 22, 23
    };

    const int nPoints = CentralitySet.size();

    // Check that all years have the expected number of centrality bins.
    for (int yearIndex = 0; yearIndex < nYears; ++yearIndex) {

        if (MeanPtDiff_ResultsArray[yearIndex].size() != nPoints) {
            cerr << "Error: Number of centrality bins for PbPb "
                 << PbPbYears[yearIndex]
                 << " does not match CentralitySet." << endl;
            return;
        }
    }

    // ppRef reference measurement.
    const double ppRefMean =
        ppRef_PtDifferenceStruct.meanPtDiff;

    const double ppRefError =
        ppRef_PtDifferenceStruct.meanPtDiffError;


    // Arrays to store the four graphs.
    TGraphErrors* graphs[nYears];

    // Variables for automatic y-axis range calculation.
    double yMin = 0.0;
    double yMax = 0.0;
    bool firstPoint = true;


    // ==========================================================
    // Create the four TGraphErrors objects.
    // ==========================================================

    for (int yearIndex = 0; yearIndex < nYears; ++yearIndex) {

        graphs[yearIndex] = new TGraphErrors(nPoints);

        basicGraphFormatting(graphs[yearIndex]);

        graphs[yearIndex]->SetMarkerStyle(markerStyles[yearIndex]);
        graphs[yearIndex]->SetMarkerSize(1.0);
        graphs[yearIndex]->SetMarkerColor(colors[yearIndex]);
        graphs[yearIndex]->SetLineColor(colors[yearIndex]);
        graphs[yearIndex]->SetLineWidth(2);

        for (int i = 0; i < nPoints; ++i) {

            const auto& results =
                MeanPtDiff_ResultsArray[yearIndex][i];

            // Calculate the difference relative to ppRef.
            double meanDiff =
                results.meanPtDiff - ppRefMean;

            // Propagate statistical uncertainties.
            double meanError = std::sqrt(
                std::pow(results.meanPtDiffError, 2) +
                std::pow(ppRefError, 2)
            );

            // x-coordinate identifies the centrality bin.
            double x = i + 1;

            graphs[yearIndex]->SetPoint(i, x, meanDiff);
            graphs[yearIndex]->SetPointError(i, 0.0, meanError);

            // Update y-axis range.
            if (firstPoint) {
                yMin = meanDiff - meanError;
                yMax = meanDiff + meanError;
                firstPoint = false;
            }
            else {
                yMin = std::min(yMin, meanDiff - meanError);
                yMax = std::max(yMax, meanDiff + meanError);
            }
        }
    }


    // ==========================================================
    // Create canvas and frame.
    // ==========================================================

    TCanvas* c = new TCanvas(
        "c_MeanPtDiff_byCentrality",
        "Mean pT difference vs Centrality",
        1000, 700
    );

    basicCanvasFormatting(c);

    TH1D* frame = new TH1D(
        "frame_meanPtDiff_byCentrality",
        "",
        nPoints,
        0.5,
        nPoints + 0.5
    );

    basicHistFormatting(frame);

    // Centrality labels.
    for (int i = 0; i < nPoints; ++i) {

        std::string label = Form(
            "%.0f-%.0f%%",
            CentralitySet[i].first,
            CentralitySet[i].second
        );

        frame->GetXaxis()->SetBinLabel(i + 1, label.c_str());
    }

    // Add some margin to the y-axis range.
    double yRange = yMax - yMin;

    if (yRange == 0.0)
        yRange = 0.1;

    yMin -= 0.20 * yRange;
    yMax += 0.20 * yRange;

    // Make sure zero is visible.
    yMin = std::min(yMin, 0.0);
    yMax = std::max(yMax, 0.0);

    frame->SetMinimum(yMin);
    frame->SetMaximum(yMax);

    frame->GetXaxis()->SetTickLength(0.0);
    frame->GetXaxis()->SetTitle("Centrality bin");

    frame->GetYaxis()->SetTitle(
        "#Delta #bar{p_{T}}^{PbPb} - #Delta #bar{p_{T}}^{ppRef}"
    );

    frame->GetYaxis()->CenterTitle(true);
    frame->GetYaxis()->SetTitleOffset(1.3);
    frame->GetYaxis()->SetLabelSize(0.03);

    frame->Draw("AXIS");


    // ==========================================================
    // Draw reference line at zero.
    // ==========================================================

    TLine* zeroLine = new TLine(
        0.5, 0.0,
        nPoints + 0.5, 0.0
    );

    zeroLine->SetLineColor(kGray + 1);
    zeroLine->SetLineStyle(7);
    zeroLine->SetLineWidth(2);

    zeroLine->Draw();


    // ==========================================================
    // Draw the four PbPb graphs.
    // ==========================================================

    TLegend* legend = new TLegend(0.72, 0.68, 0.88, 0.87);

    basicLegendFormatting(legend);

    for (int yearIndex = 0; yearIndex < nYears; ++yearIndex) {

        graphs[yearIndex]->Draw("P SAME");

        std::string legendLabel =
            "PbPb " + std::to_string(PbPbYears[yearIndex]);

        legend->AddEntry(
            graphs[yearIndex],
            legendLabel.c_str(),
            "p"
        );
    }

    legend->Draw();


    // ==========================================================
    // CMS labels and plot specifications.
    // ==========================================================

    drawLatexText("#bf{CMS}", 0.13, 0.93, 0.042);
    drawLatexText("#it{Internal}", 0.2, 0.93, 0.034);

    drawLatexText(
        "p_{T}^{#mu} > 20 GeV, |#eta^{#mu}| < 2.4",
        0.2, 0.85, 0.03
    );

    drawLatexText(
        "60 < M_{#mu#mu} < 120 GeV",
        0.2, 0.8, 0.03
    );


    // ==========================================================
    // Save plot.
    // ==========================================================

    c->Update();

    std::string outputName =
        "MeanPtDiff_vs_Centrality_byYear" + plot_extension;

    c->SaveAs(outputName.c_str());


    // ==========================================================
    // Clean up.
    // ==========================================================

    for (int yearIndex = 0; yearIndex < nYears; ++yearIndex)
        delete graphs[yearIndex];

    delete zeroLine;
    delete legend;
    delete frame;
    delete c;

    cout << "Plot successfully saved to "
         << outputName << endl;

}



void MakePlot_MultiplePads(){

    const int nYears = 4;
    const int PbPbYears[nYears] = {2023, 2024, 2025, 2026};

    const int nPoints = CentralitySet.size();

    const int colors[nYears] = {
        kRed + 1,
        kBlue + 1,
        kGreen + 2,
        kMagenta + 1
    };

    const int markerStyles[nYears] = {
        20, 21, 22, 23
    };

    // Check that all years have the expected number of centrality bins.
    for (int yearIndex = 0; yearIndex < nYears; ++yearIndex) {

        if (MeanPtDiff_ResultsArray[yearIndex].size() != nPoints) {
            cerr << "Error: Number of centrality bins for PbPb "
                 << PbPbYears[yearIndex]
                 << " does not match CentralitySet." << endl;
            return;
        }
    }

    // ppRef reference measurement.
    const double ppRefMean =
        ppRef_PtDifferenceStruct.meanPtDiff;

    const double ppRefError =
        ppRef_PtDifferenceStruct.meanPtDiffError;


    // ==========================================================
    // Calculate all graph points and determine common y-axis range.
    // ==========================================================

    double yMin = 0.0;
    double yMax = 0.0;
    bool firstPoint = true;

    std::vector<std::vector<double>> yValues(
        nYears, std::vector<double>(nPoints)
    );

    std::vector<std::vector<double>> yErrors(
        nYears, std::vector<double>(nPoints)
    );

    for (int yearIndex = 0; yearIndex < nYears; ++yearIndex) {

        for (int i = 0; i < nPoints; ++i) {

            const auto& results =
                MeanPtDiff_ResultsArray[yearIndex][i];

            yValues[yearIndex][i] =
                results.meanPtDiff - ppRefMean;

            yErrors[yearIndex][i] = std::sqrt(
                std::pow(results.meanPtDiffError, 2) +
                std::pow(ppRefError, 2)
            );

            double lower =
                yValues[yearIndex][i] - yErrors[yearIndex][i];

            double upper =
                yValues[yearIndex][i] + yErrors[yearIndex][i];

            if (firstPoint) {
                yMin = lower;
                yMax = upper;
                firstPoint = false;
            }
            else {
                yMin = std::min(yMin, lower);
                yMax = std::max(yMax, upper);
            }
        }
    }

    // Add margins and make sure zero is visible.
    double yRange = yMax - yMin;

    if (yRange == 0.0)
        yRange = 0.1;

    yMin -= 0.20 * yRange;
    yMax += 0.20 * yRange;

    yMin = std::min(yMin, 0.0);
    yMax = std::max(yMax, 0.0);


    // ==========================================================
    // Create canvas with four pads.
    // ==========================================================

    TCanvas* c = new TCanvas(
        "c_MeanPtDiff_byCentrality",
        "Mean pT difference vs Centrality",
        1200, 900
    );

    c->Divide(2, 2, 0.001, 0.001);


    // ==========================================================
    // Loop over years and draw one graph per pad.
    // ==========================================================

    for (int yearIndex = 0; yearIndex < nYears; ++yearIndex) {

        c->cd(yearIndex + 1);

        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.10);
        gPad->SetBottomMargin(0.15);

        // ------------------------------------------------------
        // Create graph.
        // ------------------------------------------------------

        TGraphErrors* graph = new TGraphErrors(nPoints);

        for (int i = 0; i < nPoints; ++i) {

            graph->SetPoint(i, i + 1, yValues[yearIndex][i]);

            graph->SetPointError(
                i, 0.0, yErrors[yearIndex][i]
            );
        }

        basicGraphFormatting(graph);

        graph->SetMarkerStyle(markerStyles[yearIndex]);
        graph->SetMarkerSize(1.0);
        graph->SetMarkerColor(colors[yearIndex]);
        graph->SetLineColor(colors[yearIndex]);
        graph->SetLineWidth(2);


        // ------------------------------------------------------
        // Create frame.
        // ------------------------------------------------------

        TH1D* frame = new TH1D(
            Form("frame_meanPtDiff_%d", PbPbYears[yearIndex]),
            "",
            nPoints,
            0.5,
            nPoints + 0.5
        );

        basicHistFormatting(frame);

        for (int i = 0; i < nPoints; ++i) {

            std::string label = Form(
                "%.0f-%.0f%%",
                CentralitySet[i].first,
                CentralitySet[i].second
            );

            frame->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        }

        frame->SetMinimum(yMin);
        frame->SetMaximum(yMax);

        frame->GetXaxis()->SetTickLength(0.0);
        frame->GetXaxis()->SetTitle("Centrality bin");

        frame->GetYaxis()->SetTitle(
            "#Delta #bar{p_{T}}^{PbPb} - #Delta #bar{p_{T}}^{ppRef}"
        );

        frame->GetYaxis()->CenterTitle(true);
        frame->GetYaxis()->SetTitleOffset(1.3);
        frame->GetYaxis()->SetLabelSize(0.035);
        frame->GetYaxis()->SetTitleSize(0.04);

        frame->Draw("AXIS");


        // ------------------------------------------------------
        // Draw zero reference line.
        // ------------------------------------------------------

        TLine* zeroLine = new TLine(
            0.5, 0.0,
            nPoints + 0.5, 0.0
        );

        zeroLine->SetLineColor(kGray + 1);
        zeroLine->SetLineStyle(7);
        zeroLine->SetLineWidth(2);

        zeroLine->Draw();


        // ------------------------------------------------------
        // Draw ppRef reference line and uncertainty band.
        // ------------------------------------------------------

        TLine* ppRefLine = new TLine(
            0.5, 0.0,
            nPoints + 0.5, 0.0
        );

        ppRefLine->SetLineColor(kCyan - 3);
        ppRefLine->SetLineStyle(1);
        ppRefLine->SetLineWidth(2);

        // Since the plotted observable is relative to ppRef,
        // its reference value is zero.
        // The ppRef uncertainty band is shown around zero.

        TBox* ppRefBand = new TBox(
            0.5, -ppRefError,
            nPoints + 0.5, ppRefError
        );

        ppRefBand->SetFillStyle(1001);
        ppRefBand->SetFillColorAlpha(kCyan - 3, 0.25);
        ppRefBand->SetLineWidth(0);

        ppRefBand->Draw();
        ppRefLine->Draw();


        // ------------------------------------------------------
        // Draw graph.
        // ------------------------------------------------------

        graph->Draw("P SAME");


        // ------------------------------------------------------
        // Legend.
        // ------------------------------------------------------

        TLegend* legend = new TLegend(0.66, 0.78, 0.91, 0.90);

        basicLegendFormatting(legend);

        legend->AddEntry(
            graph,
            Form("PbPb %d", PbPbYears[yearIndex]),
            "p"
        );

        legend->AddEntry(
            ppRefLine,
            "ppRef 2024",
            "l"
        );

        legend->Draw();


        // ------------------------------------------------------
        // CMS labels and plot specifications.
        // ------------------------------------------------------

        drawLatexText("#bf{CMS}", 0.15, 0.93, 0.045);
        drawLatexText("#it{Internal}", 0.25, 0.93, 0.035);

        drawLatexText(
            Form("PbPb %d", PbPbYears[yearIndex]),
            0.20, 0.83, 0.035
        );

        drawLatexText(
            "p_{T}^{#mu} > 20 GeV, |#eta^{#mu}| < 2.4",
            0.20, 0.76, 0.027
        );

        drawLatexText(
            "60 < M_{#mu#mu} < 120 GeV",
            0.20, 0.71, 0.027
        );

        gPad->Update();


        // ------------------------------------------------------
        // Clean up objects associated with this pad.
        // ------------------------------------------------------

        delete ppRefLine;
        delete ppRefBand;
        delete zeroLine;
        delete legend;
        delete graph;
        delete frame;
    }


    // ==========================================================
    // Save canvas.
    // ==========================================================

    c->Update();

    std::string outputName =
        "MeanPtDiff_vs_Centrality_byYear" + plot_extension;

    c->SaveAs(outputName.c_str());

    delete c;

    cout << "Plot successfully saved to "
         << outputName << endl;
}