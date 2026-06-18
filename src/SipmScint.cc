#include "SipmBarActionInitialization.hh"
#include "SipmBarDetectorConstruction.hh"

#include <G4OpticalPhysics.hh>
#include <G4OpticalParameters.hh>
#include <G4PhysListFactory.hh>
#include <G4UIExecutive.hh>
#include <G4UImanager.hh>
#include <G4VisExecutive.hh>
#include <G4RunManagerFactory.hh>
#include <G4Threading.hh>
#include <Randomize.hh>

#include <algorithm>
#include <memory>

int main(int argc, char** argv)
{
  // Interactive (no args) → Serial for OpenGL
  // Batch (with macro arg)  → MT for speed
#ifdef G4MULTITHREADED
  std::unique_ptr<G4RunManager> runManager;
  if (argc <= 1) {
    runManager.reset(
      G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial));
  } else {
    runManager.reset(
      G4RunManagerFactory::CreateRunManager(G4RunManagerType::MT));
    const G4int hw = std::max(1, G4Threading::G4GetNumberOfCores());
    const G4int nThreads = std::min(hw, 16);
    runManager->SetNumberOfThreads(nThreads);
  }
#else
  auto runManager = std::unique_ptr<G4RunManager>(
    G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial));
#endif

  auto* detector = new SipmBarDetectorConstruction();
  runManager->SetUserInitialization(detector);

  G4PhysListFactory physFactory;
  auto* physicsList = physFactory.GetReferencePhysList("FTFP_BERT");
  auto* opticalPhysics = new G4OpticalPhysics();
  physicsList->RegisterPhysics(opticalPhysics);
  G4OpticalParameters::Instance()->SetScintTrackSecondariesFirst(true);
  runManager->SetUserInitialization(physicsList);

  runManager->SetUserInitialization(new SipmBarActionInitialization(detector));

  auto* visManager = new G4VisExecutive();
  visManager->Initialize();

  auto* uiManager = G4UImanager::GetUIpointer();

  if (argc <= 1) {
    // Interactive mode
    auto* ui = new G4UIExecutive(argc, argv);

    // Load detector config BEFORE /run/initialize
    // Users can change this in macros/config_*.mac
    uiManager->ApplyCommand("/control/execute macros/config_single.mac");

    runManager->Initialize();
    uiManager->ApplyCommand("/control/execute macros/init.mac");
    ui->SessionStart();
    delete ui;
  }
  else {
    // Batch: the macro should contain config commands + /run/initialize + /run/beamOn
    G4String command  = "/control/execute ";
    G4String fileName = argv[1];
    uiManager->ApplyCommand(command + fileName);
  }

  delete visManager;
  return 0;
}