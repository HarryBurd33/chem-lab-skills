// Add reviewed annotations to a copied spectrum. Never reprocess the data here.
function chemLabJob() {
    var cfg = CONFIG_JSON, result = {status: "started", candidates: []};
    var saveSettings = new Settings("NMR/Save");
    var hadCompression = saveSettings.childKeys().indexOf("FtCompressionD") >= 0;
    var previousCompression = saveSettings.value("FtCompressionD");
    function write(name, value, raw) {
        var f = new File(cfg.out + "/" + name);
        if (!f.open(File.WriteOnly)) throw Error("Cannot write " + name);
        var ts = new TextStream(f); ts.write(raw ? value : JSON.stringify(value)); ts.flush(); f.close();
    }
    function text(html, y) {
        var t = new Text(draw.text('<font color="#000000">' + html + '</font>', true)), p = mainWindow.activeDocument.curPage();
        t.color = "white";
        t.width = 260;
        t.translate(p.left + 12 - t.left, p.top + y - t.top);
        t.update();
        return t;
    }
    try {
        saveSettings.setValue("FtCompressionD", 1.0);
        if (!serialization.open(cfg.input)) throw Error("Cannot open source workup");
        var doc = mainWindow.activeDocument, specs = doc.itemsByName("NMR Spectrum");
        if (specs.length !== 1) throw Error("Expected one spectrum");
        var spec = new NMRSpectrum(specs[0]), i, j;
        var list = new Integrals();
        var integratedLabels = [];
        result.native_integrals = [];
        for (i = 0; i < cfg.regions.length; i++) {
            var r = cfg.regions[i];
            if (spec.nucleus() !== "1H" || r.role !== "analyte") continue;
            var integral = new Integral(spec, new SpectrumRegion(r.from, r.to), false);
            list.append(integral);
            integratedLabels.push(r.label);
            if (cfg.normalize === r.label) list.normValue = integral.integralValue() / r.protons;
        }
        spec.setIntegrals(list); spec.update();
        for (i = 0; i < list.count; i++) result.native_integrals.push({label: integratedLabels[i], value: list.at(i).integralValue(), normalized: cfg.normalize ? list.at(i).integralValue(list.normValue) : null});
        for (i = 0; i < cfg.candidates.length; i++) {
            var candidate = cfg.candidates[i];
            var page = doc.addPage();
            serialization.importFile([candidate.path], "", doc);
            var mols = doc.itemsByName("Molecule"), mol = new Molecule(mols[mols.length - 1]);
            if (!mol.isValid()) throw Error("Candidate import failed");
            var graphics = mol.graphicProperties(); graphics.showLabel = true; graphics.labelMacro = "{atomNum}";
            mol.setGraphicProperties(graphics);
            var ratio = mol.height / mol.width; mol.width = 220; mol.height = Math.min(125, 220 * ratio);
            mol.translate(page.left + 25 - mol.left, page.top + 35 - mol.top); mol.update();
            text("<h2>Candidate " + candidate.candidate + " - atom numbers</h2><p>Candidate structure; configuration only as supplied. See comparison pages for evidence.</p>", 8);
            write("candidate-" + candidate.candidate + "-mnova.mol", mol.getMolfile(), true);
            var atoms = mol.atoms(), numbers = [];
            for (j = 0; j < atoms.length; j++) numbers.push(String(atoms[j].number));
            result.candidates.push({candidate: candidate.candidate, atom_count: mol.atomCount, numbers: numbers});
        }
        for (i = 0; i < cfg.report_pages.length; i++) {
            var reportPage = doc.addPage();
            text(cfg.report_pages[i], 8);
        }
        doc.setCurPageIndex(0);
        doc.update();
        serialization.save(cfg.out + "/annotated.mnova", "mnova");
        serialization.save(cfg.out + "/annotated.pdf", "pdf");
        result.page_count = doc.pageCount(); result.status = "annotated_requires_visual_review";
    } catch (e) {result.status = "error"; result.error = String(e);}
    finally {
        if (hadCompression) saveSettings.setValue("FtCompressionD", previousCompression);
        else saveSettings.remove("FtCompressionD");
    }
    write("native-result.json", result);
}
