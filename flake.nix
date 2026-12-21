{
  description = "Almost-uniform sampler";
  inputs = {
    nixpkgs.url = "github:nixos/nixpkgs/nixpkgs-unstable";
    # The releases the CMake build pins too. meel-cadical, meel-cadiback and treedecomp
    # are not used by unigen directly, but our deps (cryptominisat, arjun, approxmc)
    # pull them in, and approxmc's exported config needs treedecomp. Declare them
    # here as single anchors so the whole tree shares one of each.
    meel-cadical = {
      url = "github:meelgroup/cadical?ref=rel-3.0.1-meel.1";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    meel-cadiback = {
      url = "github:meelgroup/cadiback?ref=rel-0.3.0";
      inputs.nixpkgs.follows = "nixpkgs";
      inputs.meel-cadical.follows = "meel-cadical";
    };
    treedecomp = {
      url = "github:meelgroup/treedecomp/main";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    cryptominisat = {
      url = "github:msoos/cryptominisat?ref=release/v5.18.1";
      inputs.nixpkgs.follows = "nixpkgs";
      inputs.meel-cadiback.follows = "meel-cadiback";
    };
    sbva = {
      url = "github:meelgroup/sbva/306d037a4f4d787312f99d2a139b66be741344d5";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    arjun = {
      url = "github:meelgroup/arjun?ref=release/v2.11.0";
      inputs.nixpkgs.follows = "nixpkgs";
      inputs.meel-cadiback.follows = "meel-cadiback";
      inputs.meel-cadical.follows = "meel-cadical";
      inputs.cryptominisat.follows = "cryptominisat";
      inputs.sbva.follows = "sbva";
      inputs.treedecomp.follows = "treedecomp";
    };
    approxmc = {
      url = "github:meelgroup/approxmc?ref=release/v4.4.3";
      inputs.nixpkgs.follows = "nixpkgs";
      inputs.meel-cadiback.follows = "meel-cadiback";
      inputs.arjun.follows = "arjun";
      inputs.cryptominisat.follows = "cryptominisat";
      inputs.sbva.follows = "sbva";
      inputs.treedecomp.follows = "treedecomp";
    };
  };
  outputs =
    {
      self,
      nixpkgs,
      meel-cadical,
      meel-cadiback,
      treedecomp,
      cryptominisat,
      sbva,
      arjun,
      approxmc,
    }:
    let
      inherit (nixpkgs) lib;
      systems = lib.intersectLists lib.systems.flakeExposed lib.platforms.linux;
      forAllSystems = lib.genAttrs systems;
      nixpkgsFor = forAllSystems (system: nixpkgs.legacyPackages.${system});
      fs = lib.fileset;
      unigen-package =
        {
          stdenv,
          cmake,
          autoPatchelfHook,
          pkg-config,
          gmp,
          mpfr,
          zlib,
          cryptominisat,
          sbva,
          arjun,
          approxmc,
          treedecomp,
        }:
        stdenv.mkDerivation {
          name = "unigen";
          src = fs.toSource {
            root = ./.;
            fileset = fs.unions [
              ./CMakeLists.txt
              ./cmake
              ./src
              ./unigenConfig.cmake.in
              ./pyproject.toml
            ];
          };
          nativeBuildInputs = [
            cmake
            autoPatchelfHook
            pkg-config
          ];
          cmakeFlags = [
            "-Dcryptominisat5_DIR=${cryptominisat}/lib/cmake/cryptominisat5"
            "-Darjun_DIR=${arjun}/lib/cmake/arjun"
            "-Dapproxmc_DIR=${approxmc}/lib/cmake/approxmc"
          ];
          buildInputs = [
            gmp
            mpfr
            zlib
            cryptominisat
            sbva
            arjun
            approxmc
            treedecomp
          ];
        };
    in
    {
      packages = forAllSystems (
        system:
        let
          unigen = nixpkgsFor.${system}.callPackage unigen-package {
            cryptominisat = cryptominisat.packages.${system}.cryptominisat;
            sbva = sbva.packages.${system}.sbva;
            arjun = arjun.packages.${system}.arjun;
            approxmc = approxmc.packages.${system}.approxmc;
            treedecomp = treedecomp.packages.${system}.treedecomp;
          };
        in
        {
          inherit unigen;
          default = unigen;
        }
      );
    };
}
