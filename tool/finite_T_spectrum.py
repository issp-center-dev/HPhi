from pathlib import Path
import shutil
import subprocess
import tempfile
import numpy as np


class CalcSpectrum:
    def __init__(self, filename, T_list, exct, eta, header="zvo", output_dir="./output"):
        self.filename = filename
        self.T_list = T_list
        if exct <= 0:
            raise ValueError("exct must be positive")
        self.exct = exct
        self.eta = eta
        self.header = header
        self.output_dir = Path(output_dir)

    def Make_Spectrum_Input(self, work):
        # Run the native eigenstate loop. It uses E_n as the real shift and
        # retains the configured imaginary broadening (including the default).
        names = Path("namelist.def").read_text().splitlines()
        files = {}
        other = []
        for line in names:
            fields = line.split()
            if fields and fields[0].lower() in ("calcmod", "modpara", "spectrumvec"):
                files[fields[0].lower()] = Path(fields[1])
            else:
                other.append(line)

        def copy_settings(key, excluded, extra):
            kept = []
            for line in files[key].read_text().splitlines():
                fields = line.split()
                if not fields or line.startswith("#") or fields[0].lower() in excluded:
                    continue
                # HPhi reads CDataFileHead on the sixth non-comment ModPara line.
                if key == "modpara" and len(kept) == 5:
                    if len(fields) < 2 or fields[1] != self.header:
                        raise ValueError("CDataFileHead does not match the spectrum header")
                    line = f"CDataFileHead {work.name}/{self.header}"
                kept.append(line)
            dest = work / (key + ".def")
            dest.write_text("\n".join(kept + [extra]) + "\n")
            return dest

        calc = copy_settings("calcmod", {"calcspec", "calcspectrum", "outputexvec"}, "CalcSpec 1")
        params = copy_settings("modpara", {"spectrumloopexct"}, f"SpectrumLoopExct {self.exct}")
        names = work / "namelist.def"
        names.write_text("\n".join(other + [f"CalcMod {calc}", f"ModPara {params}",
                                           f"SpectrumVec {self.header}_eigenvec"]) + "\n")
        return names

    def run_spectrum(self, executable):
        with tempfile.TemporaryDirectory(dir=self.output_dir) as tmp:
            work = self.output_dir / Path(tmp).name
            energy = f"{self.header}_energy.dat"
            shutil.copyfile(self.output_dir / energy, work / energy)
            self.get_energies(work)
            names = self.Make_Spectrum_Input(work)
            subprocess.run([executable, "-e", names], check=True)
            self.read_spectrum(work)
            # Publish only after all the new spectra have been validated.
            for idx in range(self.exct):
                name = f"{self.header}_DynamicalGreen_{idx}.dat"
                (work / name).replace(self.output_dir / name)

    def read_spectrum(self, directory):
        spectrum_dict = {}
        for idx in range(self.exct):
            path = directory / f"{self.header}_DynamicalGreen_{idx}.dat"
            rows = np.loadtxt(path, ndmin=2)
            if not len(rows) or rows.shape[1] != 4 or not np.isfinite(rows).all():
                raise ValueError(f"Invalid spectrum in {path}")
            grid = rows[:, 0] + 1j*rows[:, 1]
            if idx == 0:
                frequencies = grid
            elif grid.shape != frequencies.shape or not np.allclose(grid, frequencies, rtol=0, atol=1e-10):
                raise ValueError(f"Inconsistent frequency grid in {path}")
            spectrum_dict[idx] = rows[:, 2] + 1j*rows[:, 3]
        self.spectrums_dict = spectrum_dict
        self.frequencies = frequencies
        return spectrum_dict

    def get_energies(self, directory):
        energy_list = []
        with (directory / f"{self.header}_energy.dat").open() as f:
            for line in f:
                words = line.split()
                if words and words[0] == "Energy":
                    value = float(words[1]) if len(words) >= 2 else np.nan
                    if not np.isfinite(value):
                        raise ValueError(f"Invalid energy for state {len(energy_list)}")
                    energy_list.append(value)
                    if len(energy_list) == self.exct:
                        break
        if len(energy_list) != self.exct:
            raise ValueError(f"Expected {self.exct} energies, found {len(energy_list)}")
        self.energy_list = energy_list
        self.ene_min = energy_list[0]
        self.ene_max = energy_list[-1]
        for T in self.T_list:
            eta_ene = np.exp(-(self.ene_max-self.ene_min)/T)
            print("T = {}: exp[-beta(ene_max-ene_min)] = {}".format(T, eta_ene))
            if eta_ene > self.eta:
                print("Warning: At T = {}, eta_ene is larger than eta.".format(T))
        return energy_list

    def get_finite_T_spectrum(self):
        spectra = [self.spectrums_dict[i] for i in range(self.exct)]
        delta = np.array(self.energy_list) - self.ene_min
        self.finite_T_spectrum_dict = {}
        for T in self.T_list:
            weights = np.exp(-delta / T)
            self.finite_T_spectrum_dict[T] = np.average(spectra, axis=0, weights=weights)
        return self.frequencies, self.finite_T_spectrum_dict

    def print_finite_T_spectrum(self, file_name = "Dynamical_Green"):
        for key, spectrum in self.finite_T_spectrum_dict.items():
            file_name_T = self.header + "_" + file_name + "_T_{}.dat".format(key)
            with (self.output_dir / file_name_T).open("w") as fw:
                for idx, value in enumerate(spectrum):
                    fw.write("{} {} {} {}\n".format(self.frequencies[idx].real, self.frequencies[idx].imag, value.real, value.imag))


path_hphi = "./HPhi"
output_dir = "./output"
filename = "TEST"
header = "zvo"
T_list = [0.01, 0.02, 0.03, 0.04, 0.05]
exct = 20
eta = 1e-4

if __name__ == "__main__":
    calcspectrum = CalcSpectrum(filename, T_list, exct, eta, header, output_dir)
    calcspectrum.run_spectrum(path_hphi)
    calcspectrum.get_finite_T_spectrum()
    calcspectrum.print_finite_T_spectrum()
