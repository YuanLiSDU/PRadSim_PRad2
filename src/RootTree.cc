//
// RootTree.cc
// Developer : Chao Gu
// History:
//   Jan 2017, C. Gu, Add for ROOT support.
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "RootTree.hh"

#include "TROOT.h"
#include "TError.h"
#include "TObject.h"
#include "TFile.h"
#include "TTree.h"
#include "TList.h"
#include "TNamed.h"

#include <iostream>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

RootTree::RootTree(const char *filename)
{
    fFile = new TFile(filename, "RECREATE");
    fTree = new TTree("T", "Simulation Results");
    fTree->GetUserInfo()->Add(new TNamed("PositionFrame",
        "left-handed positions (mm): X=-world_X, Y=world_Y, Z=world_Z-target_center_Z; angles remain Geant4"));
    fTree->GetUserInfo()->Add(new TNamed("PositionZFrame",
        "target-centered: z = world_z - target_center_z; unit mm"));
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

RootTree::~RootTree()
{
    fFile->Write("", TObject::kOverwrite);
    fFile->Close();
    fFile->Delete();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RootTree::FillTree()
{
    fTree->Fill();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
