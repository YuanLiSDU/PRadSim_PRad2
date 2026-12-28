#ifndef OutputCoordinates_h
#define OutputCoordinates_h 1

#include "G4Exception.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4VPhysicalVolume.hh"

namespace OutputCoordinates {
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
