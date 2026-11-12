// Original local adapter; CONFIG_JSON is replaced with a JSON-encoded job object.
function chemLabJob() {
    var cfg = CONFIG_JSON;
    var result = {status: "started", warnings: []};
    var saveSettings = new Settings("NMR/Save");
    var hadCompression = saveSettings.childKeys().indexOf("FtCompressionD") >= 0;
    var previousCompression = saveSettings.value("FtCompressionD");
    function writeJSON(name, value) {
        var f = new File(cfg.out + "/" + name);
        if (!f.open(File.WriteOnly)) throw Error("Cannot write " + name);
        var ts = new TextStream(f);
        ts.write(JSON.stringify(value)); ts.flush(); f.close();
    }
    function primitives(obj) {
        var v = {}, k, x;
        for (k in obj) {
            if (k.indexOf("(") >= 0) continue;
            try {
                x = obj[k];
                if (typeof x === "string" || typeof x === "number" || typeof x === "boolean") v[k] = x;
            } catch (ignored) {}
        }
        return v;
    }
    function items(collection) {
        var rows = [], i;
        for (i = 0; i < collection.count; i++) rows.push(primitives(collection.at(i)));
        return rows;
    }
    try {
        saveSettings.setValue("FtCompressionD", 1.0);
        result.ft_save_compression = "lossless (ratio 1.0)";
        writeJSON("native-result.json", result);
        if (!serialization.open(cfg.input)) throw Error("Mnova import failed");
        var spec = new NMRSpectrum(nmr.activeSpectrum());
        if (!spec.isValid() || spec.dimCount !== 1) throw Error("Requires a valid 1D spectrum");
        result.nucleus = spec.nucleus();
        if (result.nucleus !== cfg.nucleus) throw Error("Nucleus disagrees with checked acquisition metadata");
        var p = new NMRProcessing(spec.proc);
        // Import establishes the vendor-specific FT, digital filter and phasing.
        // Apply only explicitly logged adjustments; never choose by candidate fit.
        p.setParameter("BC.apply", cfg.baseline);
        p.setParameter("pp.apply", true);
        if (cfg.regions.length) {
            var regs = [], i;
            for (i = 0; i < cfg.regions.length; i++) regs.push(new SpectrumRegion(cfg.regions[i].from, cfg.regions[i].to));
            p.setParameter("integration.method", "Predefined");
            p.setParameter("integration.regions", regs);
            p.setParameter("integration.apply", true);
        }
        spec.proc = p;
        spec.process();
        if (cfg.reference) spec.reference(1, cfg.reference.observed, cfg.reference.target, false, 0.0, "Reference " + cfg.reference.target + " ppm");
        spec.title = cfg.title;
        if (cfg.note) spec.comment = cfg.note;
        spec.update();
        var count = spec.count(), freq = spec.frequency(), low = spec.hz() / freq;
        var step = spec.scaleWidth() / count / freq, values = [], n;
        for (n = 0; n < count; n++) values.push(spec.real(n));
        writeJSON("series.json", {nucleus: result.nucleus, frequency_mhz: freq,
            x_start_ppm: low + (count - 1) * step, x_step_ppm: -step, values: values});
        result.frequency_mhz = freq; result.solvent = spec.solvent;
        result.processing = {};
        var names = ["FT", "PC", "BC", "zf", "Apodization[1]", "ref", "pp", "integration"];
        for (n = 0; n < names.length; n++) result.processing[names[n]] = String(spec.proc.getParameter(names[n]));
        result.peaks = items(spec.peaks());
        result.integrals = items(spec.integrals());
        result.original_file = spec.originalFileName;
        serialization.save(cfg.out + "/workup.mnova", "mnova");
        serialization.save(cfg.out + "/spectrum.pdf", "pdf");
        // Native JSON export in 15.0.0 was observed to produce malformed JSON.
        result.status = "processed_requires_review";
        result.warnings.push("Processing and peak picking are measured outputs, not a confirmed structure assignment.");
        writeJSON("native-result.json", result);
    } catch (e) {
        result.status = "error"; result.error = String(e);
        writeJSON("native-result.json", result);
    } finally {
        if (hadCompression) saveSettings.setValue("FtCompressionD", previousCompression);
        else saveSettings.remove("FtCompressionD");
    }
}
