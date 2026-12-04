#include "SipmBarActionInitialization.hh"
#include "SipmBarDetectorConstruction.hh"
#include "SipmFilmBoundary.hh"

#include <G4Exception.hh>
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
#include <cstdlib>
#include <memory>

// SipmScint: optical simulation of hexagonal scintillator tiles with SiPMs.
//   ./SipmScint             interactive session with the OpenGL viewer
//   ./SipmScint run.mac     batch run of a macro, multithreaded
int main(int argc, char** argv)
{
  // Interactive: one thread (for the viewer). Batch: up to 16 threads.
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

  // Reference physics list, default FTFP_BERT_EMZ (most accurate low-energy
  // EM transport). Override with PHYSLIST=<name> ./SipmScint run.mac
  const char* envList = std::getenv("PHYSLIST");
  const G4String listName = (envList && *envList) ? envList : "FTFP_BERT_EMZ";
  G4PhysListFactory physFactory;
  if (!physFactory.IsReferencePhysList(listName)) {
    G4Exception("main", "PhysList01", FatalException,
                ("PHYSLIST=" + listName + " is not a Geant4 reference "
                 "physics list").c_str());
  }
  auto* physicsList = physFactory.GetReferencePhysList(listName);
  auto* opticalPhysics = new G4OpticalPhysics();
  physicsList->RegisterPhysics(opticalPhysics);
  // Boundary process for the thin air film of the near-contact side wrap
  // (active only with /sipm/det/sideContactGap > 0).
  physicsList->RegisterPhysics(new SipmFilmPhysics());

  auto* optParams = G4OpticalParameters::Instance();
  optParams->SetScintTrackSecondariesFirst(true);
  // Finite scintillation rise time (Geant4 default: off). The value is set
  // per material with /sipm/optics/ej20x/riseTime.
  optParams->SetScintFiniteRiseTime(true);
  // Re-emitted (self-absorbed) photons get an exponential delay.
  optParams->SetWLSTimeProfile("exponential");
  runManager->SetUserInitialization(physicsList);

  runManager->SetUserInitialization(new SipmBarActionInitialization(detector));

  auto* visManager = new G4VisExecutive();
  visManager->Initialize();

  auto* uiManager = G4UImanager::GetUIpointer();

  if (argc <= 1) {
    auto* ui = new G4UIExecutive(argc, argv);

    // Geometry and optics BEFORE /run/initialize. To look at another set-up,
    // change the geometry macro here (any file in macros/geometry/).
    uiManager->ApplyCommand("/control/execute macros/geometry/single_cell.mac");
    uiManager->ApplyCommand("/control/execute macros/physics/physics_reference.mac");

    runManager->Initialize();
    uiManager->ApplyCommand("/control/execute macros/vis/vis.mac");
    ui->SessionStart();
    delete ui;
  }
  else {
    // Batch: the macro holds the settings, /run/initialize and /run/beamOn.
    G4String command  = "/control/execute ";
    G4String fileName = argv[1];
    uiManager->ApplyCommand(command + fileName);
  }

  delete visManager;
  return 0;
}