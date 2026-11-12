// Read a saved document without processing, then export its measured series.
function chemLabJob() {
    var cfg = CONFIG_JSON, result = {status: "started"};
    function write(name, value, raw) {
        var f = new File(cfg.out + "/" + name);
        if (!f.open(File.WriteOnly)) throw Error("Cannot write " + name);
        var stream = new TextStream(f);
        stream.write(raw ? value : JSON.stringify(value)); stream.flush(); f.close();
    }
    try {
        if (!serialization.open(cfg.input)) throw Error("Cannot reopen native project");
        var doc = mainWindow.activeDocument;
        var spectra = doc.itemsByName("NMR Spectrum");
        if (spectra.length !== 1) throw Error("Expected exactly one saved spectrum");
        var spec = new NMRSpectrum(spectra[0]);
        if (!spec.isValid() || spec.dimCount !== 1) throw Error("Invalid saved 1D spectrum");
        var count = spec.count(), freq = spec.frequency(), low = spec.hz() / freq;
        var step = spec.scaleWidth() / count / freq, values = [], i;
        for (i = 0; i < count; i++) values.push(spec.real(i));
        write("series.json", {nucleus: spec.nucleus(), frequency_mhz: freq,
            x_start_ppm: low + (count - 1) * step, x_step_ppm: -step, values: values});
        result.status = "readback_complete";
        result.solvent = spec.solvent;
        result.spectrum_count = spectra.length;
        result.page_count = doc.pageCount();
        result.molecule_count = doc.itemsByName("Molecule").length;
        result.candidates = [];
        var mols = doc.itemsByName("Molecule"), j;
        for (i = 0; i < mols.length; i++) {
            var mol = new Molecule(mols[i]), atoms = mol.atoms(), numbers = [];
            for (j = 0; j < atoms.length; j++) numbers.push(String(atoms[j].number));
            write("candidate-" + (i + 1) + "-mnova.mol", mol.getMolfile(), true);
            result.candidates.push({candidate:i+1, atom_count:mol.atomCount, numbers:numbers});
        }
    } catch (e) {result.status = "error"; result.error = String(e);}
    write("native-result.json", result);
}
