{
  description = "Środowisko uruchomieniowe NixOS dla Rejestratora X-Y Analog Discovery 2 (ad2_xy_recorder.py)";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
  };

  outputs = { self, nixpkgs }:
    let
      supportedSystems = [ "x86_64-linux" "aarch64-linux" ];
      forAllSystems = nixpkgs.lib.genAttrs supportedSystems;
    in
    {
      devShells = forAllSystems (system:
        let
          pkgs = import nixpkgs {
            inherit system;
          };

          pythonEnv = pkgs.python3.withPackages (ps: with ps; [
            pyqt6
            pyqtgraph
            numpy
            pyopengl
          ]);

          runtimeLibs = with pkgs; [
            libusb1
            udev
            stdenv.cc.cc.lib
            libGL
            libxkbcommon
            glib
            fontconfig
            freetype
            dbus
            wayland
            libx11
            libxext
            libxrender
            libxi
            libxcursor
            libxrandr
            libxcb
            libxcb-util
            libxcb-image
            libxcb-keysyms
            libxcb-render-util
            libxcb-wm
          ];

          setupDigilentEnv = ''
            # Wykrycie bezpośrednich ścieżek w /nix/store dla WaveForms (libdwf.so) oraz Adept Runtime (libdmgr.so)
            # UWAGA: Nie dodajemy /run/current-system/sw/lib do LD_LIBRARY_PATH, aby nie powodować konfliktu wersji Qt6!
            DIGILENT_LIB_DIRS=""

            for base_dir in "/run/current-system/sw" "$HOME/.nix-profile" "/etc/profiles/per-user/$USER"; do
              if [ -e "$base_dir/lib/libdwf.so" ]; then
                export LIBDWF_PATH="$(readlink -f "$base_dir/lib/libdwf.so")"
                WAVEFORMS_STORE="$(dirname "$(dirname "$LIBDWF_PATH")")"
                DIGILENT_LIB_DIRS="$WAVEFORMS_STORE/lib"
                # WaveForms pod NixOS używa rewrite-usr.so (przekierowanie /usr/share/digilent do /nix/store)
                if [ -e "$WAVEFORMS_STORE/lib/rewrite-usr.so" ]; then
                  export LD_PRELOAD="$WAVEFORMS_STORE/lib/rewrite-usr.so''${LD_PRELOAD:+:$LD_PRELOAD}"
                fi
                if [ -d "$WAVEFORMS_STORE/share" ]; then
                  export XDG_DATA_DIRS="$WAVEFORMS_STORE/share''${XDG_DATA_DIRS:+:$XDG_DATA_DIRS}"
                fi
                break
              fi
            done

            for base_dir in "/run/current-system/sw" "$HOME/.nix-profile" "/etc/profiles/per-user/$USER"; do
              if [ -e "$base_dir/lib/libdmgr.so" ]; then
                ADEPT_LIB="$(readlink -f "$base_dir/lib/libdmgr.so")"
                ADEPT_STORE="$(dirname "$(dirname "$ADEPT_LIB")")"
                DIGILENT_LIB_DIRS="''${DIGILENT_LIB_DIRS:+$DIGILENT_LIB_DIRS:}$ADEPT_STORE/lib"
                if [ -e "$ADEPT_STORE/etc/digilent-adept.conf" ]; then
                  export DIGILENT_ADEPT_CONF="$ADEPT_STORE/etc/digilent-adept.conf"
                fi
                break
              fi
            done

            export LD_LIBRARY_PATH="${pkgs.lib.makeLibraryPath runtimeLibs}''${DIGILENT_LIB_DIRS:+:$DIGILENT_LIB_DIRS}"
          '';
        in
        {
          default = pkgs.mkShell {
            name = "ad2-xy-recorder-env";

            packages = [
              pythonEnv
              pkgs.qt6.qtbase
              pkgs.qt6.qtwayland
              pkgs.libusb1
            ];

            shellHook = ''
              ${setupDigilentEnv}

              # Konfiguracja wtyczek platformowych Qt6 (Wayland / X11) w nix develop
              export QT_PLUGIN_PATH="${pkgs.qt6.qtbase}/${pkgs.qt6.qtbase.qtPluginPrefix}:${pkgs.qt6.qtwayland}/${pkgs.qt6.qtbase.qtPluginPrefix}"
              export QT_QPA_PLATFORM_PLUGIN_PATH="${pkgs.qt6.qtbase}/${pkgs.qt6.qtbase.qtPluginPrefix}/platforms"

              echo "=================================================================="
              echo " Środowisko NixOS: Rejestrator X-Y Analog Discovery 2 gotowe!"
              echo " Python:      $(python3 --version)"
              echo " LIBDWF_PATH: ''${LIBDWF_PATH:-NIE ZNALEZIONO}"
              echo " ADEPT_CONF:  ''${DIGILENT_ADEPT_CONF:-NIE ZNALEZIONO}"
              echo " Uruchomienie programu:"
              echo "   python3 ad2_xy_recorder.py"
              echo "=================================================================="
            '';
          };
        }
      );

      # Możliwość bezpośredniego uruchomienia również przez: nix run
      apps = forAllSystems (system:
        let
          pkgs = import nixpkgs { inherit system; };
          pythonEnv = pkgs.python3.withPackages (ps: with ps; [
            pyqt6
            pyqtgraph
            numpy
            pyopengl
          ]);
          launcher = pkgs.writeShellApplication {
            name = "ad2-xy-recorder";
            runtimeInputs = [ pythonEnv pkgs.qt6.qtbase pkgs.qt6.qtwayland pkgs.coreutils ];
            text = ''
              DIGILENT_LIB_DIRS=""
              if [ -e "/run/current-system/sw/lib/libdwf.so" ]; then
                export LIBDWF_PATH
                LIBDWF_PATH="$(readlink -f /run/current-system/sw/lib/libdwf.so)"
                WAVEFORMS_STORE="$(dirname "$(dirname "$LIBDWF_PATH")")"
                DIGILENT_LIB_DIRS="$WAVEFORMS_STORE/lib"
                if [ -e "$WAVEFORMS_STORE/lib/rewrite-usr.so" ]; then
                  export LD_PRELOAD="$WAVEFORMS_STORE/lib/rewrite-usr.so''${LD_PRELOAD:+:$LD_PRELOAD}"
                fi
              fi
              if [ -e "/run/current-system/sw/lib/libdmgr.so" ]; then
                ADEPT_STORE="$(dirname "$(dirname "$(readlink -f /run/current-system/sw/lib/libdmgr.so)")")"
                DIGILENT_LIB_DIRS="''${DIGILENT_LIB_DIRS:+$DIGILENT_LIB_DIRS:}$ADEPT_STORE/lib"
                if [ -e "$ADEPT_STORE/etc/digilent-adept.conf" ]; then
                  export DIGILENT_ADEPT_CONF="$ADEPT_STORE/etc/digilent-adept.conf"
                fi
              fi
              export LD_LIBRARY_PATH="''${DIGILENT_LIB_DIRS}''${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
              export QT_PLUGIN_PATH="${pkgs.qt6.qtbase}/${pkgs.qt6.qtbase.qtPluginPrefix}:${pkgs.qt6.qtwayland}/${pkgs.qt6.qtbase.qtPluginPrefix}"
              exec python3 ${./ad2_xy_recorder.py} "$@"
            '';
          };
        in
        {
          default = {
            type = "app";
            program = "${launcher}/bin/ad2-xy-recorder";
          };
        }
      );
    };
}
