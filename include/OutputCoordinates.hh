#ifndef OutputCoordinates_h
#define OutputCoordinates_h 1

#include "G4Exception.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4VPhysicalVolume.hh"

namespace OutputCoordinates {
// ROOT positions use a left-handed frame; transport and input macros stay in Geant4.
inline G4double X(G4double worldX)
{
    return -worldX;
}

// The target container is placed directly in the world in every geometry mode.
inline G4double TargetCenterZ()
{
    const auto *target = G4PhysicalVolumeStore::GetInstance()->GetVolume("Target Container", false);
    if (!target) {
        G4Exception("OutputCoordinates::TargetCenterZ", "MissingTarget", FatalException,
                    "Cannot define target-relative output coordinates without the target container.");
        return 0.;
    }
    return target->GetObjectTranslation().z();
}
}

#endif
