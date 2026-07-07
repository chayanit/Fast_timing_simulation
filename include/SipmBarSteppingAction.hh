#pragma once
#include <G4Types.hh>           
#include <G4Threading.hh>      
#include <G4UserSteppingAction.hh>
#include <unordered_map>

class SipmBarSteppingAction : public G4UserSteppingAction
{
 public:
  SipmBarSteppingAction()  = default;
  ~SipmBarSteppingAction() override = default;

  void UserSteppingAction(const G4Step* step) override;

  static G4int GetReflectionCount(G4int trackId);
  static G4int GetScatterCount(G4int trackId);
  static G4int GetProducedCount();

  static void ResetCounters();

 private:
  static G4ThreadLocal std::unordered_map<G4int, G4int>* fReflCount;
  static G4ThreadLocal std::unordered_map<G4int, G4int>* fScatterCount;
  static G4ThreadLocal G4int fProducedCount;
};