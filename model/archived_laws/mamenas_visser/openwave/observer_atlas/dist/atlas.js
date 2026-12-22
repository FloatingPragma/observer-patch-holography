import { families, order, symbols, generation, readouts, forces } from "./guide.js";

const $ = (q) => document.querySelector(q);
const esc = (s) =>
  String(s).replace(
    /[&<>"']/g,
    (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c],
  );
const num = (n) => new Intl.NumberFormat("en-US").format(n);
const pct = (n, d) => (d ? ((100 * n) / d).toFixed(2) + "%" : "—");
const clean = (s) =>
  String(s).toLowerCase().normalize("NFKC").replace(/[−–]/g, "-").replace(/[‐‑]/g, "-").trim();
const tabs = {
  particles: [
    "Particle candidates",
    "17 elementary types, their conjugate channels, and two composite nucleons.",
  ],
  properties: ["Particle properties", "Charge, spatial spin, colour and rest-mass measurements for each candidate and its controls."],
  measurements: ["Measurement bench", "Charge, energy and mass measurements with their controls and independent continuum comparisons."],
  hypotheses: ["Hypothesis tests", "Competing explanations tested on the same preparations, with the measurements that distinguish them."],
  excitations: [
    "Recorded excitations",
    "Read from an observer’s measurement to the particle hypotheses it can support.",
  ],
  defects: [
    "Protected shapes",
    "Six sphere levels cover 96 shapes and 832 inequivalent port roles. Enter any 12-bit word to find its representative under proper rotations.",
  ],
  masses: ["Mass measurements", "Rest-mass and gravity experiments, plus calibrated comparisons for all 19 particle targets."],
  symmetry: ["Symmetry", "Compare the carrier rotations, the local current response and the matter multiplets."],
  forces: ["Interactions", "Three Standard Model forces and a separate comparison for gravity."],
};
let db, items, page, selected;
const filters = Object.fromEntries(Object.keys(tabs).map((k) => [k, { q: "", group: "" }]));
let level = "13";
const roleTitle = {
  particles: "target",
  properties: "target",
  hypotheses: "test",
  measurements: "instrument",
  excitations: "readout",
  defects: "shape",
  forces: "interaction",
  masses: "entry",
  symmetry: "study",
};
const link = (tab, id, label, css = "chip") =>
  `<a class="${css}" href="#${tab}/${encodeURIComponent(id)}">${esc(label)}</a>`;
const sourceLinks = (keys) =>
  `<div class="links source-links">${[...new Set(keys)].filter((k) => db.sourceTitles[k]).map((k) => {
    const action = k.endsWith("_download") ? "download" : 'target="_blank" rel="noopener"';
    return `<a href="sources/${k}" ${action}>${esc(db.sourceTitles[k])}</a>`;
  }).join("")}</div>`;
const section = (h, body) => `<section class="section"><h3>${esc(h)}</h3>${body}</section>`;
const para = (t) => `<p>${esc(t)}</p>`;
const box = (h, t) => `<div class="box"><h3>${esc(h)}</h3>${para(t)}</div>`;
function hrefGroup(tab, ids) {
  return `<div class="links">${ids.map((id) => link(tab, id, entry(tab, id).label)).join("")}</div>`;
}
function entry(tab, id) {
  return items[tab].find((s) => s.key === id);
}
function linksFromReadout(id) {
  return readouts.filter((r) => r.targets.includes(id));
}
function shapeLabel(w) {
  const n = w.split("1").length - 1;
  if (n === 0) return "All-zero cell";
  if (n === 12) return "All-one cell";
  if (n === 1) return "Single excess";
  if (n === 11) return "Single vacancy";
  return (
    {
      110000000000: "Adjacent pair",
      101000000000: "Distance-two pair",
      "011000000000": "Antipodal pair",
    }[w] || n + " marked ports"
  );
}
function populationEntry(s) {
  return {
    ...s,
    key: s.word,
    label: s.word,
    group: s.marked_ports + " marked",
    sym: "",
    alias: shapeLabel(s.word),
  };
}
function createIndex() {
  const records = Object.fromEntries(db.particles.map((r) => [r.id, r]));
  const part = order.map((id) => {
    const r = records[id],
      signed = db.conjugates.filter((c) => c.id === id);
    const alias = [
      id,
      r.partner,
      symbols[id],
      r.particle,
      particleMapping(id).name,
      ...signed.flatMap((c) => [c.name, ...c.aliases]),
    ];
    if (["photon", "gluon"].includes(id)) alias.push("massless", "gauge boson");
    if (id === "photon") alias.push("gamma", "light");
    if (id === "gluon") alias.push("gluons", "octet", ...db.measure.modes.map((c) => c.id));
    if (id === "proton" || id === "neutron") alias.push("anti-" + id, "anti" + id, r.SM_valence_content);
    if (generation[id]) alias.push("generation " + generation[id]);
    return {
      ...r,
      key: id,
      label: r.family === "Quarks" ? r.particle : r.name,
      group: r.family,
      sym: symbols[id],
      alias: alias.join(" "),
      signed,
    };
  });
  return {
    particles: [
      { key: "map", label: "Compare all particle assignments", group: "Overview", alias: "standard model evidence candidates" },
      ...part,
    ],
    measurements: db.metrology.studies.map((r) => ({...r,label:r.title,group:"Observer instruments",alias:[r.question,r.result,...r.targets.map((id)=>records[id].name)].join(" ")})),
    hypotheses: db.hypotheses.map((r) => ({ ...r, label: r.title, group: r.family,
      alias: [r.question, r.result, ...r.alternatives, ...r.targets.map((id) => records[id].name)].join(" ") })),
    properties: part.map((r) => ({ ...r, alias: [r.alias, db.properties[r.id].charge,
      db.properties[r.id].spin, db.properties[r.id].colour, db.properties[r.id].mass,
      ...(db.properties[r.id].components || []).map((v) => v.label)].join(" ") })),
    masses: [
      { key: "recoil", label: "Rest mass from recoil", group: "Mass instruments", sym: "m", alias: "mass shell energy kick volume rest spectrum" },
      { key: "reverse", label: "Electron mass with an independent standard", group: "Mass instruments", sym: "e", alias: "reverse electron muon Z energy calibration charged lepton" },
      { key: "gravity", label: "Mass from geometry", group: "Mass instruments", sym: "G", alias: "volume gravitational active mass contraction clock area" },
      ...part.map((r) => ({ ...r, ...db.mass.targets[r.id] })),
    ],
    symmetry: db.mass.symmetries.map((r) => ({ ...r, alias: [r.lead, r.finding, ...r.rows.flat()].join(" ") })),
    defects: db.shapes.map(populationEntry),
    excitations: readouts.map((r) => ({
      ...r,
      key: r.id,
      label: r.name,
      sym: r.symbol,
      alias: [r.short, ...r.targets.map((t) => records[t].name)].join(" "),
    })),
    forces: forces.map((f) => ({
      ...f,
      key: f.id,
      label: f.name,
      sym: f.symbol,
      alias: [
        f.mediator,
        f.symmetry,
        f.id === "gravity" ? "gravity graviton" : "",
        ...f.targets.map((t) => records[t].name),
      ].join(" "),
    })),
  };
}
function header(kicker, title, props, lead, sym = "") {
  return `<header class="detail-head"><div class="kicker">${esc(kicker)}</div><div class="title-line">${sym ? `<span class="tile" aria-hidden="true">${esc(sym)}</span>` : ""}<div><h2 id="entry-title">${esc(title)}</h2><div class="props">${props.map((p) => `<span>${esc(p)}</span>`).join("")}</div></div></div>${lead ? `<p class="lead">${esc(lead)}</p>` : ""}</header>`;
}
function bars(title, heads, rows, caption) {
  return `<figure class="chart"><h3>${esc(title)}</h3><div class="look"><table class="chart-table"><thead><tr><th>Detector</th>${heads.map((h) => `<th class="num" scope="col">${esc(h)}</th>`).join("")}</tr></thead><tbody>${rows.map(([label, ...values]) => `<tr><th scope="row">${esc(label)}</th>${values.map(([n, d], i) => `<td>${num(n)}<span class="bar ${i ? "second" : ""}" aria-hidden="true"><i style="width:${(100 * n) / d}%"></i></span></td>`).join("")}</tr>`).join("")}</tbody></table></div><figcaption>${esc(caption)}</figcaption></figure>`;
}
function measuredChart(id) {
  const m = db.measure;
  if (id === "polar") {
    const c = m.circular,
      labs = c.opposite_circular_launches;
    const rows = [
      ["Source · port " + c.source_port, "source_plus"],
      ["Receiver · port " + c.receiver_port, "remote_plus"],
    ].map(([label, k]) => [label, ...labs.map((a) => [a[k].yes, a[k].yes + a[k].no])]);
    const shots = labs[0].source_plus.yes + labs[0].source_plus.no;
    return bars(
      "Circular analyzer clicks",
      ["Positive launch", "Negative launch"],
      rows,
      `Each bank has ${num(shots)} trials. Both distant settings have predicted click probability ½. Observed counts fluctuate independently.`,
    );
  }
  if (id === "octet") {
    return `<figure class="chart"><h3>Blind identification of the eight modes</h3><div class="look"><table class="table"><thead><tr><th scope="col">Mode</th><th scope="col">Calibrated direction</th><th scope="col">Lab A lower bound</th><th scope="col">Lab B lower bound</th></tr></thead><tbody>${m.modes.map((r) => `<tr><th scope="row">${r.id}</th><td>${esc(r.name)}</td>${r.lower.map((v, i) => `<td title="Recovered ${esc(r.labs[i].join(", "))} in lot ${esc(r.lot)}">${v.toFixed(6)}</td>`).join("")}</tr>`).join("")}</tbody></table></div><figcaption>Lower bounds on fidelity to the addressed mode. Both readers recovered each hidden label. The pair and face surveys share at least ${num(100 * m.confidence)}% simultaneous coverage.</figcaption></figure>`;
  }
  if (id === "axes") {
    const banks = m.transitions;
    const rows = [
      ["x to y", "x_to_y"],
      ["y to x", "y_to_x"],
      ["Axial spectator", "axis_to_y"],
    ].map(([l, k]) => [l, ...banks.map((b) => [b[k].yes, b[k].yes + b[k].no])]);
    return bars(
      "Transitions at the first accepted tick",
      ["Lab A", "Lab B"],
      rows,
      "Each setting has " +
        num(banks[0].x_to_y.yes + banks[0].x_to_y.no) +
        " trials per lab. The x and y tags label internal analyzer axes.",
    );
  }
  if (id === "route") {
    const f = m.flight,
      n = f.field_shots;
    return bars(
      "Distant arrivals after one accepted tick",
      ["Native", "Coherent route"],
      [
        [
          "Corner receiver",
          [f.one_tick_native_corner.counts[1], n],
          [f.one_tick_routed_corner.counts[1], n],
        ],
      ],
      "Counts in " + num(n) + " trials per arm with the same receiver and tick record.",
    );
  }
  if (id === "face") {
    return `<figure class="chart"><h3>One face, two material references</h3><div class="look"><table class="table"><thead><tr><th>Face word</th><th>One-mark reference</th><th>Two-mark reference</th><th>Fidelity lower bound¹</th></tr></thead><tbody>${Object.entries(
      m.faces,
    )
      .sort()
      .map(
        ([w, r]) =>
          `<tr><th scope="row"><code>${w}</code></th><td>${signed(r.readings[0])}</td><td>${signed(r.conjugate[0])}</td><td>${Math.min(...r.lower).toFixed(6)}</td></tr>`,
      )
      .join(
        "",
      )}</tbody></table></div><figcaption>Material counts are relative to the reference. ¹ Smaller of the two labs’ bounds for the antisymmetric mode, at least 99% simultaneous coverage with the colour survey.</figcaption></figure>`;
  }
  if (id === "scalar") {
    return `<figure class="chart"><h3>Two sources compared with the same reference</h3><div class="look"><table class="table"><thead><tr><th>Launch</th><th>Measured mismatch</th><th>95% interval¹</th></tr></thead><tbody>${m.scalar.map((r, i) => `<tr><th scope="row">${i ? "Pure, same sector" : "Uniform, opposite sector"}</th><td>${r.swap.phi_estimate.toFixed(4)}</td><td>${r.swap.phi_interval.map((v) => v.toFixed(4)).join(" – ")}</td></tr>`).join("")}</tbody></table></div><figcaption>¹ Per contrast estimate. Both preparations give the same theoretical squared mismatch.</figcaption></figure>`;
  }
  return "";
}
function signed(n) {
  return n > 0 ? "+" + n : String(n).replace("-", "−");
}
function eligibleFace(mark) {
  const count = db.shapes.filter((s) => s.face_marks.includes(mark)).length;
  const example = mark === 1 ? "100000000000" : "110000000000";
  return `<a class="chip" href="#defects/${example}?face=${mark}">${count} shapes with ${mark === 1 ? "a one-mark" : "a two-mark"} face</a>`;
}
function particleSupport(r, probe) {
  if (probe.id === "face") {
    const marks = r.id === "neutron" ? [1] : r.id === "proton" ? [2] : [1, 2];
    return section(
      "From a face to a sphere defect",
      para(
        "The released face supplies three sector readings. The remaining nine ports are unrestricted by this test. Inspect the sphere shapes containing an eligible face under the one-mark material reference. The sphere detectors measured polarization and sector labels. Certifying the antisymmetric mode on such a face requires joint internal measurements.",
      ) + `<div class="links">${marks.map(eligibleFace).join("")}</div>`,
    );
  }
  if (probe.shapes.length) {
    const text =
      probe.id === "octet"
        ? "Both colour readers recovered the eight modes on an all-zero sector word in prepared stocks. Sphere cells with that word have measured polarization counts. The formation experiment did not apply the eight-mode analyzer to them."
        : probe.id === "polar"
          ? "The two circular launches occupy the first sector on the real reference host. An all-zero sphere cell can also develop an interior polarization click. The sphere reader measures departure from its launch axis and cannot distinguish the two circular signs."
          : "The two-rail field encoding uses first-sector material. The sphere runs measure polarization on cells with the same sector word. The travelling packet was measured on a supplied spatial route.";
    return section("Compare the sphere defect", para(text) + hrefGroup("defects", probe.shapes));
  }
  return section(
    "Relation to the sphere defects",
    para(
      "This preparation tests selected internal modes. Its detector does not single out a twelve-port sector shape. The sphere population can be compared once the same internal analyzer is applied at those addresses.",
    ) + hrefGroup("excitations", [probe.id]),
  );
}
function particleMapping(id) {
  return db.particleMap.find((group) => group.targets.includes(id));
}

function mappingEvidence(group) {
  return para(group.measurement) +
    '<p><strong>Premise to establish</strong> ' + esc(group.premise) + '</p>' +
    sourceLinks(group.sources);
}

function renderParticleMap() {
  const cards = db.particleMap.map((group) => section(group.name,
    para(group.candidate) + hrefGroup("particles", group.targets) +
    '<details><summary>Measurements and controls</summary>' + mappingEvidence(group) + '</details>'
  )).join("");
  return header("Mamenas–Visser law", "Standard Model particle map", [],
    "Measured candidate roles for 17 elementary types and two nucleons. Each entry identifies the preparation and the premise that would connect it to the named particle.") +
    '<div class="detail-body">' + cards +
    section("Continuum particle properties",
      '<a class="link-line" href="https://pdg.lbl.gov/2026/listings/particle_properties.html" target="_blank" rel="noopener">2026 Review of Particle Physics</a>') +
    '</div>';
}

function renderParticle(r) {
  if (r.key === "map") return renderParticleMap();
  const probes = linksFromReadout(r.id),
    probe = probes[0];
  const massless = ["photon", "gluon"].includes(r.id);
  const props = ["SM target spin " + r.SM_spin, "SM charge " + r.SM_charge_in_e + " e"];
  if (massless) props.push("Massless SM target");
  if (generation[r.id]) props.push("Generation " + generation[r.id]);
  if (r.SM_valence_content) props.push("Valence " + r.SM_valence_content);
  let report = para(probe.what);
  if (probe.id === "face" && r.family === "Quarks") report += para(probe.reach);
  const assignment = db.assignments[r.id];
  const ties = r.species_tied_on_this_measurement || [];
  const channels = r.signed.length
    ? r.signed.map((c) => c.name + " (" + c.SM_charge_in_e + " e)").join(", ")
    : r.partner;
  const ref = r.conjugate_candidate;
  const conjugate = ref
    ? `With the two-mark reference the candidate ${r.partner} has face word ${ref.sector_word_up_to_relabelling} up to relabelling and material charge ${signed(ref.relative_material_charge)}. ${r.conjugate_record}`
    : r.conjugate_or_signed_reading;
  const mapping = particleMapping(r.id);
  let body = section("Candidate assignment", mappingEvidence(mapping) +
    link("particles", "map", "Compare all assignments")) +
    section("What the finite theorem establishes", para(assignment.consequence) + para(assignment.premise));
  if (r.id === "e") {
    body += section("How to identify the electron before weighing it",
      dataTable(["Observable", "What the two stations need to establish on the same source"], [
        ["Electric charge", "One negative unit relative to a positive reference, carried with the object and recovered by an independent electromagnetic probe."],
        ["Spatial spin and exchange", "A spin-½ response under calibrated spatial rotations, and an exchange interference sign for independently prepared identical particles."],
        ["Lepton interactions", "A colour-singlet response on a calibrated strong-current probe, and a left-handed weak charged current to the electron-neutrino channel."],
        ["First generation", "The terminal, stable charged daughter under passive decays. The controlled family selects this role in both laboratories. A free sphere donor still needs the same identification."],
      ]) + para("Magnetic precession with g near 2, and a positron with opposite electric charge and equal mass, supply independent checks.") +
      link("masses", "reverse", "Weigh the terminal daughter against a neutral standard"));
    const items = db.electronRows.map((row) =>
      '<details class="electron-row"><summary>' + esc(row.id + " · " + row.title) +
      ' <strong>' + esc(row.grade) + '</strong></summary>' + para(row.criterion) + para(row.note) +
      sourceLinks(row.sources) + '</details>').join("");
    body += section("OpenWave electron rows",
      para("Two observers recorded 19,323,236 nonzero cyclic recoils on natural sphere donors. The free density grating spread, and the orbital hand could be recovered from the recorded flight. A free rest energy remains open. After physical exchange, 334,096,431 of 334,096,432 pairs from the same prepared host gave a negative comparison. Independently prepared partners with matching individual records gave about one third. The difference certifies entanglement of the common-host pair.") +
      para("OW-01–03 are partial, OW-04 is demonstrated for finite free persistence and OW-05–07 are open. All seven full-credit filings are on hold.") +
      items + sourceLinks(["electron_transport_bundle_download", "electron_transport", "electron_transport_review", "electron_transport_science_download", "electron_observations_bundle_download", "electron_observations", "electron_observations_review", "electron_observations_science_download", "electron_closure_bundle_download", "electron_closure", "electron_closure_review", "electron_closure_science_download", "electron_followup", "electron_followup_review", "electron_followup_science_download", "electron_packets", "electron_packet_review", "electron_openwave", "electron_release_review"]));
  }
  body += section("Measured properties", link("properties", r.id, "Charge, spin, colour and mass of " + r.label));
  body += meterLinks([r.id]) + section("Tests of competing explanations", hypothesisLinks(r.id));
  body += section("Which source was measured", para(assignment.scope) + sourceLinks(assignment.sources));
  body += section("What would distinguish this particle", para(assignment.remaining));
  body += section("Earlier observer readings", report + measuredChart(probe.id));
  const study = db.familyStudies?.[r.family];
  if (study) {
    body += section(
      "Family experiment and mass measurement",
      para(study.finding) + para(study.mass) + link("masses", r.id, "Mass calibration for " + r.label) + sourceLinks([study.study, study.study + "_data"]),
    );
  }
  body += section(
    "Closest alternative",
    para(r.nearest_alternative_or_exclusion) +
      (ties.length
        ? `<p class="note">The same readout also fits these species.</p>${hrefGroup("particles", ties)}`
        : ""),
  );
  body +=
    particleSupport(r, probe) +
    section(
      "Conjugate and signed channels",
      `<p><strong>${esc(channels)}</strong></p>${para(conjugate)}`,
    );
  const force = forces.filter((f) => f.targets.includes(r.id) || f.responders.includes(r.id));
  body += section(
    "Trace the assignment",
    hrefGroup(
      "excitations",
      probes.map((p) => p.id),
    ) +
      (force.length
        ? hrefGroup(
            "forces",
            force.map((f) => f.id),
          )
        : "") +
      sourceLinks([...probe.sources, "assignments"]),
  );
  return (
    header(r.group, r.label, props, mapping.candidate, r.sym) +
    `<div class="detail-body">${body}</div>`
  );
}
function levelControl() {
  return `<div class="level"><label for="level">Sphere level</label><select id="level">${Object.keys(
    db.levels,
  )
    .map(
      (k) =>
        `<option value="${k}" ${k === level ? "selected" : ""}>Level ${k} · ${num(db.levels[k])} cells</option>`,
    )
    .join("")}</select></div>`;
}
function boundaryEvidence() {
  const l = db.activation.find((a) => String(a.level) === level);
  const rows = l.counts[0],
    sum = (i) => rows.reduce((n, a) => n + a[i], 0);
  const witness = db.controls.find((r) => String(r.level) === level);
  let html = `<p>${num(sum(0))} all-zero cells contain ${num(sum(1))} interior ports. The readers recorded ${num(sum(4))} interior coincidences after the second internal sweep, spread across ${num(sum(5))} cells.</p>`;
  if (!sum(0))
    html = `<p>The level-${level} run has no all-zero cells. This level supplies no trials for the interior comparison.</p>`;
  if (rows[0][1])
    html += `<p class="note">With no active gateway, the readers recorded ${num(rows[0][4])} coincidences at ${num(rows[0][1])} eligible interior ports.</p>`;
  if (witness) {
    const g = witness.active_gateway;
    html += `<div class="callout"><strong>Cell ${num(witness.cell)} · interior port ${witness.port}</strong><p>Initial readers (${witness.initial_interior_detector_AB.join(", ")}). After service at gateway ${g.port}, facing cell ${num(g.peer_cell)} port ${g.peer_port}, the readers report (${witness.cases.enabled.interior_detector_AB.join(", ")}). Holding the gateway under matched draws gives (${witness.cases.held.interior_detector_AB.join(", ")}).</p></div>`;
  }
  return html;
}
function dataTable(headings, rows) {
  const heads = headings.map((h) => '<th scope="col">' + esc(h) + '</th>').join("");
  const cells = rows.map(([key, ...values]) => '<tr><th scope="row">' + esc(key) + '</th>' +
    values.map((v) => '<td>' + esc(v) + '</td>').join("") + '</tr>').join("");
  return '<div class="look"><table class="table"><thead><tr>' + heads + '</tr></thead><tbody>' + cells + '</tbody></table></div>';
}
function massReadoutControls(data) {
  const options = data.runs.map((run, i) => {
    const label = run.mesh === 1 ? "Original booking" : "Mesh " + run.mesh;
    return '<optgroup label="' + label + '">' + data.ports.map((p) => '<option value="' + i + ',' + p + '"' +
      (i === data.runs.length-1 && p === data.ports[1] ? ' selected' : '') + '>' + label + ' · port ' + p + '</option>').join("") + '</optgroup>';
  }).join("");
  const readers = ["A", "B"].map((lab, i) => data.windings.map((w, j) => '<option value="' + i + ',' + j + '">Lab ' + lab + ' · winding ' + w + '</option>').join("")).join("");
  return '<div class="mass-settings"><label>Source<select id="mass-source">' + options +
    '</select></label><label>Reading<select id="mass-reader">' + readers + '</select></label></div><div id="mass-readback" aria-live="polite"></div>';
}
function updateMassReadout() {
  const [runIndex, port] = $("#mass-source").value.split(",").map(Number);
  const [station, kickIndex] = $("#mass-reader").value.split(",").map(Number);
  const data = db.restMass, run = data.runs[runIndex], lab = run.labs[station], site = lab.ports[port];
  const kick = site.moving[kickIndex], p = 2*Math.PI*kick.wavelength.winding/data.circumference;
  const energy = kick.energy_transfer, c = lab.pulse.speed, finite = kick.finite_interval;
  const result = energy > 0 ? (p*p/(2*energy)-energy/(2*c*c)).toFixed(6) + " chart mass units" :
    "The kick lowers the energy on this band. Its resting point has negative curvature.";
  $("#mass-readback").innerHTML = dataTable(["Measured quantity", "Result"], [
    ["Momentum p from wavelength", p.toFixed(6)], ["Clocked energy change ΔE", energy.toFixed(6)],
    ["Pulse speed c", c.toFixed(3)], ["Relativistic mass · p²/(2ΔE) − ΔE/(2c²)", result],
    ["Exact finite recoil mass · 99% counting interval", kick.finite_rest_mass.toFixed(6) + " [" + finite.map((v) => v.toFixed(6)).join(", ") + "]"],
    ["Independent standing energy / c²", (site.stationary.energy/(c*c)).toFixed(6)],
  ]);
}
const propertyFields = [["charge", "Electric charge"], ["spin", "Spatial spin and helicity"], ["colour", "Colour"], ["mass", "Rest mass"]];
function continuumReference(id) {
  const ref = db.metrology.continuum.targets[id];
  const paper = db.metrology.continuum.sources[ref.source];
  return section("Continuum comparison", dataTable(["Measured quantity", "Reference in our universe"], [
    ["Electric charge", ref.charge], [ref.quantity, ref.value]
  ]) + para(ref.interpretation) + '<a class="link-line" target="_blank" rel="noopener" href="' + esc(paper.url) + '">' + esc(paper.title) + '</a>');
}
function meterLinks(ids) {
  const studies = db.metrology.studies.filter((s) => s.targets.some((id) => ids.includes(id)));
  return studies.length ? section("Measurement bench", '<div class="links">' + studies.map((s) => link("measurements", s.key, s.title)).join("") + '</div>') : "";
}
function settingsSelect(id, label, choices) {
  return '<label>' + esc(label) + '<select id="' + id + '">' + choices.map(([key,name]) =>
    '<option value="' + esc(key) + '">' + esc(name) + '</option>').join("") + '</select></label>';
}
function renderMeasurement(r) {
  let controls = "";
  if (r.pairRecords) controls = settingsSelect("pair-sector","Material sector",[["0","Triplet 0"],["1","Triplet 1"]]) +
    settingsSelect("pair-word","Contact sequence",[["alternating","Alternating native"],["forward","Forward native"],["dephased_control","Dephased replay control"]]) +
    settingsSelect("pair-stop","Local completions",r.pairRecords.stops.map(n=>[String(n),String(n)]));
  if (r.decayProducts) controls = settingsSelect("product-chart","Source preparation",[["L13","Level 13"],["L12","Level 12"]]) +
    settingsSelect("product-stop","Source clock stop",[["192","192"],["96","96"]]) +
    settingsSelect("product-model","Unmeasured particle completion",[["one_heavy_neutral","One heavy neutral"],["two_massless_neutrals","Two massless neutrals"],["two_massive_neutrals","Two massive neutrals"],["charged_conjugate_pair","Charged conjugate pair"]]);
  if (r.spinReadings) controls = settingsSelect("spin-arm","Angular preparation",[
    ["returned_material","Canonical material rotation"],["spin_half","Supplied spin ½"],
    ["spin_three_halves","Supplied spin 3/2"],["higher_spin_doublet","Doublet inside spin 11/2"]]) +
    settingsSelect("spin-field","Local spin dial",[["disconnected","Disconnected"],["coupled_control","Supplied coupling"]]);
  if (r.motionLabs) controls = settingsSelect("motion-chart","Address sampling",[
    ["independent_charts","Independent orientations"],["L13","Fixed level 13"],["L12","Fixed level 12"]]) +
    settingsSelect("motion-meter","Motion detector",[["current","Signed displacement"],["grating","Moving intensity pattern"]]) +
    settingsSelect("motion-mesh","Steps per chart unit",[["64","64"],["32","32"]]);
  if (r.rolePanels) {
    const arms = {matched_return:"Matched return", passive_matched:"Cold, resonant bath", cold_passive_grid:"Cold, grid-only bath", common_turn:"Common turn"};
    const charts = {L12:"level 12", L13:"level 13", independent_charts:"independent orientations", common:"all tags served alike", L13_direct:"level 13, common turn"};
    const settings = new Map([["matched_return/L13/64","Matched return · level 13 · mesh 64"]]);
    for (const p of r.rolePanels) {
      settings.set([p.arm,p.chart,p.mesh].join("/"), [arms[p.arm],charts[p.chart],"mesh " + p.mesh].join(" · "));
    }
    controls = settingsSelect("role-setting","Source and apparatus",[...settings]) +
      settingsSelect("role-duration","Elapsed chart time",[["192","192"],["96","96"]]);
  }
  if (r.bondBench) controls = settingsSelect("bond-level","Sphere level",[["12","12"],["13","13"]]) +
    settingsSelect("bond-source","Prepared at AB",[["archive_product","Original sphere return"],["odd","Exchange-odd pair"],["even","Exchange-even pair"],["dephased","Dephased pair"],["orthogonal","Orthogonal polarizations"],["same","Identical polarizations"]]) +
    settingsSelect("bond-service","Applied services",[["idle","Idle"],["common","AB repair"],["cross","AB then BC repair"],["pinch","Turns disabled"],["routed","Repairs plus supplied swaps"]]);
  if (r.optics) controls = settingsSelect("optical-port","Level-13 port",[["1","1"],["2","2"],["4","4"],["10","10"]]) +
    settingsSelect("optical-probe","Incident signed winding",[["65536","+65,536"],["-65536","−65,536"],["131072","+131,072"],["-131072","−131,072"]]);
  if (r.impulses) controls = settingsSelect("charge-source","Material preparation",[["marked_matter","Marked constituent"],["clear_matter","Unmarked constituent"],["one_mark_triple_matter","Neutral face"],["two_mark_triple_matter","Positive face"]]) +
    settingsSelect("charge-contact","Reference and contact",[["distributed","Whole reference"],["same_slot","One slot repeated"],["fresh_slots","Independent slots"],["off","Contact off"]]);
  if (r.colourRuns) controls = settingsSelect("colour-menu", "Colour current", [["registered","Registered"],["paper","Gauge-paper quadrupole"],["balanced","Equal strength per direction"]]) +
    settingsSelect("colour-exposure","Booked contrast",[["0.0625","1/16"],["0.125","1/8"]]);
  if (r.radii) controls = settingsSelect("radius-target","Face preparation",[["neutron","One mark · neutral"],["proton","Two marks · positive"]]) +
    settingsSelect("radius-origin","Reference centre",[["geometry","Face centroid"],["maintenance","By recorded repair effort"]]) +
    settingsSelect("radius-level","Sphere level",[["13","13 · held"],["12","12 · calibration"]]);
  if (r.chargeRanks) controls = settingsSelect("charge-port","Port",Array.from({length:12},(_,i)=>[String(i),String(i)])) +
    settingsSelect("charge-services","Services offered",[["full","Five native seams"],["one_seam","One native seam"],["turn_disabled","Rotation disabled"]]);
  if (r.liveField) controls = settingsSelect("field-level","Sphere level",[["12","12"],["13","13"]]) +
    settingsSelect("field-host","Booking comparison",[["biased","Two distinct polarization references"],["homogeneous","Same reference throughout"],["pinch","Booked turn disabled"]]) +
    settingsSelect("field-phase","Separate phase receiver",[["native_far","Native distant receiver"],["near","At source"],["coherent_far","Coherent exchange"],["measured_then_exchanged","Read, then exchange"]]);
  if (r.wTransfer) controls = settingsSelect("w-service","Interaction and clock",[["stop_live","25 fired repairs · live stocks"],["stop_independent","25 fired repairs · independent stocks"],["live","7 ticks · live comparisons"],["frozen","7 ticks · fixed booking"],["exchange","7 ticks · conserving exchange"],["parked","7 ticks · parked ports"],["sector_live","7 ticks · live sector meter"],["sector_frozen","7 ticks · fixed sector meter"],["sector_exchange","7 ticks · sector exchange"]]) +
    settingsSelect("w-input","Initial emitter and receiver labels",[["01","0 and 1"],["10","1 and 0"],["00","0 and 0"],["11","1 and 1"]]);
  if (r.zScans) controls = settingsSelect("z-source","Prepared interaction",[["weak","Weak interaction"],["ordinary","Ordinary neutral oscillator"],["mirror","Weak couplings exchanged"],["photon_alone","Photon alone"],["Z_alone","Z alone"]]) +
    settingsSelect("z-frequency","Scan frequency",[["Z","Z reference"],["zero","Zero"],["lower","Lower sideband"],["upper","Upper sideband"]]) +
    settingsSelect("z-receiver","Matter receiver",[["neutral","Neutral left-handed"],["right","Charged right-handed"]]);
  let body = section("How the observers measured it",para(r.readout)) + section("Result",para(r.result)) +
    section("Quantitative comparisons",dataTable(["Test","Two-station measurement","Interpretation"],r.rows.map((row) => [row.label,row.measurement,row.interpretation])));
  if (controls) body += section(({mass:"Inspect an optical recoil",charge:"Compare impulse and work",charge_radius:"Inspect the face measurements",colour:"Inspect the colour responses",
    conserved_charge:"Read a local charge meter",field:"Read the distant detectors",w_resonance:"Follow both charge labels",z_resonance:"Compare the neutral resonances",
    electron_roles:"Compare daughters in both directions",electron_identity:"Read the bond detectors",
    electron_spin:"Compare rotation readings",electron_inertia:"Weigh the selected charged tag",
    antimatter:"Compare pair and host records",decay_products:"Inspect the emitted product"})[r.key], '<div class="mass-settings">' + controls + '</div><div id="meter-readings" aria-live="polite"></div>');
  if (r.related) body += section("Tests on the same particle assignments", '<div class="links">' + r.related.map((key) =>
    link("measurements",key,db.metrology.studies.find((study)=>study.key===key).title)).join("") + '</div>');
  body += section("Source and calibration",para(r.scope)) + section("Particle identification",para(r.remaining) + hrefGroup("properties",r.targets)) + section("Evidence",sourceLinks(r.sources));
  return header("Measurement bench",r.title,[],r.question) + '<div class="detail-body">' + body + '</div>';
}
function intervalText(x,places=5) {
  return x[0].toFixed(places) + " [" + x[1].toFixed(places) + ", " + x[2].toFixed(places) + "]";
}
function updateMeter(r) {
  if (r.pairRecords) {
    const key = "sector_" + $("#pair-sector").value + "_" + $("#pair-word").value, stop = $("#pair-stop").value;
    const p = r.pairRecords.summary[key].all_pair_probabilities[stop];
    const labs = r.pairRecords.labs.map(lab=>lab.panels[key][stop]);
    const rows = [
      ["Both hosts · computed probability",p[1][1].toFixed(8),p[1][1].toFixed(8)],
      ["Both hosts · simulated fraction",...labs.map(l=>l.host_host_fraction.toFixed(8))],
      ["Sum of signed means",...labs.map(l=>l.sum_of_signed_level_means.toFixed(7)+" ± "+l.sum_mean_error_99.toFixed(7))],
      ["Other-sector outcomes",...labs.map(l=>l.bank.draws[3].reduce((a,b)=>a+b,0)+l.bank.draws.reduce((a,row)=>a+row[3],0))],
      ["Radiation reading","Unmeasured","Unmeasured"]];
    if (r.pairChargeClosure) rows.push(["Largest drift of proposed signed charge",r.pairChargeClosure.largest_signed_meter_drift.absolute_signed_charge_drift.toFixed(8),"Computed native law"],
      ["Conserved one-port charge of the two conjugates","Equal in this meter family","Equal in this meter family"]);
    const names = ["−","host","+","other sector"];
    const arm=$("#pair-word").value === "dephased_control" ? "dephased" : "retained";
    const retained=r.pairRecords.labs.map(lab=>lab.retained_comparison["sector_"+$("#pair-sector").value+"_"+arm]);
    const erased=r.pairRecords.labs.map(lab=>lab.retained_comparison["sector_"+$("#pair-sector").value+"_erased"]);
    const paired=[
      ["Spin-zero fidelity · plus branch · computed",...retained.map(l=>l.computed_singlet_fidelity[0].toFixed(8))],
      ["Spin-zero fidelity · plus branch · counted interval",...retained.map(l=>l.conditional_singlet_fidelity_intervals_99[0].map(x=>x.toFixed(7)).join(" to "))],
      ["Separable fidelity ceiling","1/3","1/3"],
      ["Isotropic-erasure control · counted interval",...erased.map(l=>l.conditional_singlet_fidelity_intervals_99[0].map(x=>x.toFixed(7)).join(" to "))],
      ["Plus-sign admissions in four bases",...retained.map(l=>l.complete_sign_by_joint_outcome_banks.map(b=>b.draws[0].flat().reduce((a,c)=>a+c,0).toLocaleString()).join(" / "))]];
    $("#meter-readings").innerHTML = dataTable(["Pair reading","Station A","Station B"],rows) +
      para("The host is a calibrated polarization. A return to it does not establish energy release into radiation. The dephased comparison holds the native booking distribution externally.") +
      dataTable(["One retained comparison · "+arm,"Station A","Station B"],paired)+
      para("The retained-output source is a separate instrument member. Fidelity above 1/3 establishes an entangled qutrit pair. It supplies no radiation reading or physical electron-spin assignment.")+
      '<details><summary>Complete simulated pair counts</summary>' + dataTable(["Left / right", "Station A", "Station B"],names.flatMap((a,i)=>names.map((b,j)=>[a+" / "+b,...labs.map(l=>l.bank.draws[i][j].toLocaleString())]))) + '</details>';
    if (r.particleHole) {
      const p=r.particleHole;
      const departureRows=[
        ["All source and reference starts",...p.labs.map(l=>l.original_starts.toLocaleString())],
        ...[["high_high","Both highest modes"],["two_excited","Both source modes excited"],["any_positive","Any positive excitation"]].map(([key,label])=>[
          label,...p.labs.map(l=>l.events[key].count.toLocaleString()+" ["+l.events[key].probability_interval_99.map(x=>x.toFixed(8)).join(", ")+"]")]),
        ["Incoming excess Coulomb-source markers","(+1, −1) or (−1, +1)","(+1, −1) or (−1, +1)"],
        ["Final source and exterior excess markers","0 at every measured port","0 at every measured port"],
        ["Exported high/high clock excitation",p.summary.positive_high_pair_departed_clock_excitation.toFixed(10),"Commissioned source-clock units"]];
      $("#meter-readings").innerHTML+=section("Separate native particle–hole source",dataTable(["Original-start charge removal and departure","Station A","Station B"],departureRows)+
        para("The reference and source each retain all 36 enrollment classes. Native retained comparisons remove opposite regional charge defects and export neutral clock excitation. Accepted plus branches conserve the commissioned clock meter. The companion observer-time assay supplies the source generator attachment; the matched-port collection tests its actual recipient-flow map."));
    }
    if (r.matchedClockWire) {
      const w=r.matchedClockWire;
      $("#meter-readings").innerHTML+=section("Same-pair export to an identical native port clock",dataTable(["Owners · charged one-hot channel","Station A · completed / original","Station B · completed / original"],Object.keys(w.summary).map((key,i)=>[
        [20,80,320][i],...w.labs.map(l=>l[key].qualified_count.toLocaleString()+" / "+l[key].original_starts.toLocaleString())]))+
        para("The computed original-start probability is "+w.summary["0"].complete_charged_one_hot_original_probability.toFixed(12)+". The same events remove opposite finite Coulomb-source defects and deliver positive neutral generator-energy, with equal source loss and receiver gain. Both source bands are tested. The fixed-receiver controls trace that energy to the incoming orbital excitation. The local row assessment is Partial and full-credit filing is on hold: energy released by the disappearing defects is unestablished.") + sourceLinks(["ow08_fixed_receiver", "ow08_status"]));
    }
    if (r.sourceObserverTime) {
      const t=r.sourceObserverTime;
      $("#meter-readings").innerHTML+=section("The same source in an independent native clock",dataTable(["Source gap · common clock radians","Station A interval","Station B interval"],[0,1].map(b=>[
        "Triplet "+b,...t.labs.map(l=>l.rates[b+"/1.0"].gap_per_common_clock_radian_interval_99.map(x=>x.toFixed(6)).join(" to "))]))+
        para("Registered fractional service acts as a continuous full-M3 group on each occupied triplet. Independent native hands and complete process probes attach that group to the stated observer-time unit. Finite Stone uniqueness fixes its Hamiltonian gaps up to the center, which cancels from the host-relative excitation. This uses no full-M6 precommit reader and implies no mass shell."));
    }
    if (r.recipientClocks) {
      const c=r.recipientClocks;
      $("#meter-readings").innerHTML+=section("Equal spectra do not identify the receiver clock",dataTable(["Native recipient · sector","Computed excess in recipient rungs","Station A interval","Station B interval"],Object.entries(c.contexts).map(([key,row])=>[
        row.receiver_edge.join("–")+" · "+key.split("_")[1],row.recipient_rung_excess.toFixed(7),...c.labs.map(l=>l[key].actual_recipient_rung_excess_interval_99.map(x=>x.toFixed(7)).join(" to "))]))+
        para("The nearby source and receiver clocks have different axes. Their two operation orders give distinct native records. A frame-rotation control is a changed physical operation. The mismatch rejects that particular clock dictionary, without establishing negative physical energy or a law-wide obstruction."));
    }
    if (r.modalAttachment) {
      $("#meter-readings").innerHTML+=section("A tested finite field attachment",dataTable(["Common Maxwell step test","Station A","Station B"],[
        ["Held periodicity product · required at most 4",...r.modalAttachment.labs.map(l=>l.sector_1_held_stability_product_from_sector_0.map(x=>x.toFixed(6)).join(" to "))]])+
        para("The canonical cross-product profiles and the two native clock gaps exclude this common counting-metric field step. This tests a specific dictionary; another measured field or energy attachment requires its own theorem premises."));
    }
    return;
  }
  if (r.decayProducts) {
    const chart=r.decayProducts[$("#product-chart").value], stop=$("#product-stop").value, key=$("#product-model").value;
    const labs=chart.labs, products=chart.kinematic_countermodels[key], total=chart.total_records[key];
    const rows=[
      ["Inclusive emissions / original starts",...labs.map(l=>l.stops[stop].inclusive_emission.toLocaleString()+" / "+l.stops[stop].all_starts.toLocaleString())],
      ["Refused after emission",...labs.map(l=>l.stops[stop].refused_after_emission.toLocaleString())],
      ["Emission probability · computed",...labs.map(l=>l.stops[stop].computed_inclusive_emission_probability.toFixed(7))],
      ["Emission probability · count interval",...labs.map(l=>l.stops[stop].inclusive_probability_interval_99.map(x=>x.toFixed(7)).join(" to "))],
      ["Conserving energy interval",...labs.map(l=>l.conserving_energy_interval.map(x=>x.toFixed(11)).join(" to "))]];
    if (r.productSourceTransfer) rows.push(["Complete source-map residual",r.productSourceTransfer.max_residual_scientific,"Bound: 2×10⁻¹²"],
      ["Complete-source alternatives retained","Heavy neutral and charged pair","Same original record laws"]);
    $("#meter-readings").innerHTML=dataTable(["Same-release record","Station A","Station B"],rows)+
      para("Countermodel, supplied particle dictionary: every choice has the same total energy "+total.energy.toFixed(11)+", total momentum zero and total charge zero. Individual particle records are unmeasured by the original source.")+
      dataTable(["Product","Energy","Signed momentum","Rest mass (c = 1)","Electric charge"],products.map((p,i)=>[String(i+1),...p.map(x=>Number(x).toFixed(8))]));
    if (r.nativeContact) {
      const nativeRows=[0,1].flatMap(b=>[
        ["Sector "+b+" · positive native clock gap",...r.nativeContact.labs.map(l=>l.gap_calibrations[b].positive_gap_interval_99.map(x=>x.toFixed(7)).join(" to "))],
        ...[["retained","Retained · hot source"],["ordinary","Separate specimen · hot source"],["turn_disabled","Repair turn disabled · retained hot source"],["dephased","Dephased source · retained"]].map(([arm,label])=>
          ["Sector "+b+" · "+label,...r.nativeContact.labs.map(l=>{
            const s=l.summary[b+"_1.0_"+arm];
            return s.source_ground_receiver_excited.toLocaleString()+" / "+s.original_starts.toLocaleString()+" ["+s.joint_probability_interval_99.map(x=>x.toFixed(5)).join(", ")+"]";
          })])]);
      $("#meter-readings").innerHTML += section("Separate retained native contact",dataTable(["Source cooling and receiver excitation","Station A","Station B"],nativeRows)+
        para("Cold sources give zero. Receiver excess sector charge is zero relative to the same-sector ground reference. Retention supplies the transport; disabling the repair turn leaves the level table unchanged. Dephasing the source also preserves the receiving level table; its self-comparison tape differs at intermediate populations. These clock-energy records concern a different source from the reservoir above. Its physical electric-current and light-mass theorem interface remains open."));
    }
    if (r.nativePhase) {
      const phaseRows=[0,1].flatMap(b=>["retained","dephased","ordinary"].map(arm=>[
        "Sector "+b+" · "+arm,...r.nativePhase.map(lab=>{
          const s=lab.summary[b+"/"+arm];
          return s.bell_fidelity.toFixed(7)+" ["+s.fidelity_interval_99.map(x=>x.toFixed(7)).join(", ")+"]";
        })]));
      $("#meter-readings").innerHTML+=section("A quantum reference reaches the receiver",dataTable(["Bell fidelity · separable ceiling 1/2","Station A","Station B"],phaseRows)+
        para("On fresh matched cohorts, receiver X/Y recover half of the source phase. The native contact transmits an entangled quantum payload on original starts. It also resets half the input; this is not a free-propagation or mass-shell measurement."));
    }
    if (r.nativeCoulomb) {
      const sourceRows=[0,1].flatMap(b=>[["excess_from_signs_99","Excitation minus host · isotropic signs"],["excess_from_clock_99","Excitation minus host · native clock"],["standard_from_signs_99","Opposite-sector standard · signs"]].map(([key,label])=>[
        "Sector "+b+" · "+label,...r.nativeCoulomb.map(lab=>lab.sectors[b][key].map(x=>x.toFixed(6)).join(" to "))]));
      $("#meter-readings").innerHTML+=section("The same excitation as a native Coulomb source",dataTable(["Excess finite-cell source load","Station A","Station B"],sourceRows)+
        para("The emitted specimen and its ground host agree in the measured finite Coulomb-source dictionary. This entails the same finite-cell Green response. This earlier isotropic assay alone supplies a finite source-load dictionary. The actual-current and finite-inertia panels below give the joined native primary."));
    }
    if (r.nativeShell) {
      const shellRows=["4/1","10/1","10/2"].map(key=>[key.replace("/"," sites · winding "),...r.nativeShell.map(lab=>
        lab.summary[key+"/native"].absolute_temporal_recurrence_gap_lower_99.toFixed(7))]);
      $("#meter-readings").innerHTML+=section("Both public signs in the receiving wave test",dataTable(["Native cycle · recurrence gap lower bound","Station A","Station B"],shellRows)+
        para("A positive lower bound excludes the real-frequency recurrence on this emitted code and controller. Every original start contributes to the final binary detector; negative histories are not discarded. The deterministic-exchange control obeys the cosine test. Other collective sources and controllers require their own measured premises."));
    }
    if (r.nativeEnvelope) {
      const e=r.nativeEnvelope;
      const rows=[
        ["Finite centered-shell comparisons",e.summary.finite_comparisons,e.summary.finite_comparisons],
        ["Held moving comparisons",e.summary.held_moving_comparisons,e.summary.held_moving_comparisons],
        ["Uncentered active forecasts rejected",e.summary.uncentered_active_forecast_failures+" / 24",e.summary.uncentered_active_forecast_failures+" / 24"],
        ...[["mu_interval_99","Independent common phase"],["rest_half_split_interval_99","Independent resting half-split"]].map(([key,label])=>[
          label,...e.calibrations.map(lab=>lab["1.4142135623730951"][key].map(x=>x.toFixed(7)).join(" to "))])];
      $("#meter-readings").innerHTML+=section("The same emitted specimen with a measured phase reference",dataTable(["Guided envelope · radians per period","Station A","Station B"],rows)+
        para("For the earlier e/g emitted source, an independent determinant reference and common admission-gain calibration close the finite lattice phase-shell implication. The laboratory lower branch and centered envelope are distinct observables. The wire member, source filters and scheduled periods retain their declared ancestry; this earlier envelope receipt alone assigns no intrinsic mass. The actual-current and finite-inertia panels give the separate source/units join."));
    }
    if (r.actualCurrent) {
      const c=r.actualCurrent;
      $("#meter-readings").innerHTML+=section("The actual emitted material in the native current meter",dataTable(["Same-source current/clock comparison","Station A","Station B"],[
        ["Emitted minus host · held edge 4–5 voltage",...c.labs.map(l=>l.voltage.emitted["4/5"].interval_99.map(x=>x.toFixed(7)).join(" to "))],
        ["Opposite-sector standard · held edge voltage",...c.labs.map(l=>l.voltage.standard["4/5"].interval_99.map(x=>x.toFixed(7)).join(" to "))],
        ["All 30 emitted-current bounds · largest absolute endpoint",...c.labs.map(l=>Math.max(...Object.values(l.current.emitted).flatMap(r=>r.interval_99.map(Math.abs))).toFixed(7))]])+
        para("The actual cooled donor is retained. Emitted and host fields each contain two native holes; the standard contains one. Native current and clock records close literal neutrality on the same source, with nonzero raw currents and a resolved unit standard."));
    }
    if (r.transportInertia) {
      const t=r.transportInertia;
      $("#meter-readings").innerHTML+=section("The same ejectum has light finite transport inertia",dataTable(["Ring sites · all four winding probes","Station A interval envelope","Station B interval envelope"],["0","1","2"].map((level,i)=>[
        [8,16,32][i],...t.labs.map(l=>{
          const values=Object.values(l[level].ratios);
          return Math.min(...values.map(x=>x[0])).toFixed(7)+" to "+Math.max(...values.map(x=>x[1])).toFixed(7);
        })]))+dataTable(["Same source, eight native turns","Station A lower bound","Station B lower bound"],[["Relative to fixed reference",...t.labs.map(l=>Math.min(...Object.values(l["2"].heavy).map(x=>x[0])).toFixed(6))]])+
        para("Actual spatial SWAP fringes and two-lag flight records infer curvature inertia: m = ℏ T tan(γ) / ℓ². Within each board, the same rod cancels and the observed strong-hand duration ratio remains in the weak/reference comparison. Every source, launch refusal and timeout is retained. The finest result is below one nineteenth of the fixed reference; this finite operational result makes no eV or universal Lorentz rest-mass assignment."));
    }
    if (r.nativeBranch) {
      const b=r.nativeBranch;
      $("#meter-readings").innerHTML+=section("Actual source and signed phase branch",dataTable(["Donor / host · owners","Station A · signed phase","Station B · signed phase"],Object.keys(b.labs[0].readings).map(key=>[
        key.replaceAll("_"," "),...b.labs.map(l=>l.readings[key].centered_frequency_interval_99.map(x=>x.toFixed(7)).join(" to "))]))+
        para("The actual f donor emitted against axial e matches the original guide's axial blank and conjugate code. Its branch is positive; the earlier e/g branch is negative. The same source-generator sum is conserved, with commutator residual "+b.commutator+". No absolute value replaces the measured phase sign, and no physical mass is inferred from that sign alone."));
    }
    if (r.guideEnergy) {
      $("#meter-readings").innerHTML+=section("Internal drift and complete-generator conservation",dataTable(["Logical sites","Internal change · operator norm","Complete generator conservation residual"],r.guideEnergy.audits.map(a=>[
        a.size,a.internal_dial_change_operator_norm.toFixed(9),a.residual_scientific.complete_generator_conservation]))+
        para("The earlier e/g admitted guide conserves a complete spectral generator while its internal rung readings change. Internal drift alone does not establish apparatus work. Spectral conservation alone also does not identify physical energy; this earlier receipt alone does not supply that identification. The registered source-time and finite-inertia studies retain their own exact domains."));
    }
    return;
  }
  if (r.spinReadings) {
    const source = $("#spin-arm").value, dial = $("#spin-field").value;
    const fmt = x => intervalText([x.estimate, ...x.interval], 5);
    const rows = [["full_turn","360° fringe"],["mean_72_degrees","72° mean fringe"],
      ["held_36_degrees","36° spatial fringe"],["doublet_weight","Finite doublet weight"]].map(([k,label]) =>
      [label,...r.spinReadings.map(lab => fmt(lab[source][k]))]);
    const field = [["charge_in_loop_units","Signed charge"],["local_spin_gain","Local spin gain"]].map(([k,label]) =>
      [label,...r.spinField.map(lab => fmt(lab[dial][k]))]);
    $("#meter-readings").innerHTML = dataTable(["Selected angular preparation","Observer A","Observer B"],rows) +
      dataTable(["Separate transverse spinor copies","Observer A","Observer B"],field);
    return;
  }
  if (r.motionLabs) {
    const chart = $("#motion-chart").value, mesh = $("#motion-mesh").value, meter = $("#motion-meter").value;
    const prefix = chart + "/" + mesh + "/";
    const labs = ["A","B"].map(id => r.motionLabs[id][prefix+"terminal"][meter]);
    const scale = ["A","B"].map(id => r.motionLabs[id][prefix+"middle"][meter].selected.physical);
    const unbiased = ["A","B"].map(id => r.randomMotion[id][prefix+"terminal"].physical);
    const ratios = ["A","B"].map(id => r.motionRatios[id][prefix+"terminal/"+meter]);
    const mass = x => intervalText([x.MeV_c2, ...x.with_one_anchor_uncertainty], 6);
    const rows = [["Selected winding",...labs.map(l => l.selected.winding)],
      ["Measured speed in guide units",...labs.map(l => intervalText([l.selected.speed,...l.selected.speed_interval],6))],
      ["Terminal mass (MeV/c²)",...labs.map(l => mass(l.selected.physical))],
      ["Doubled-kick mass (MeV/c²)",...labs.map(l => mass(l.held.physical))],
      ["Randomized-input mass (MeV/c²)",...unbiased.map(mass)],
      ["Middle mass on the same chart (MeV/c²)",...scale.map(mass)],
      ["Terminal / middle on this chart",...ratios.map(x => intervalText([x.terminal_to_middle,...x.ratio_interval],9))]];
    let result = dataTable(["One fixed level-12 muon calibration","Observer A","Observer B"],rows) +
      para("Mass intervals include the conditional 99% counting bounds and one muon standard uncertainty. The physical electron/muon ratio is " + r.referenceRatio.toFixed(9) + ".");
    if (chart === "independent_charts" && mesh === "64") {
      const cases = [["uniform_on_L12","Fixed level-12 muon reference"],["uniform_on_uniform","Independently oriented muon reference"]];
      result += dataTable(["Rebook both sources on a shared service","99% calibration range (MeV/c²)","Nominal mesh-64 value"],cases.map(([k,label]) => {
        const record = r.rebookedMass[k];
        return [label,record.rebooked.shared_service.with_one_muon_uncertainty.map(x=>x.toFixed(7)).join(" to "),record.infinite_stock_mesh64.toFixed(8)];
      })) + para("These ranges describe fresh source bookings at the specified addresses. The second reference is a separate calibration check.");
    }
    if (mesh === "64") {
      const forecasts = r.middleForecasts.filter(test => test.terminal_chart === chart);
      const labels = {independent_charts:"Independent orientations",L12:"Fixed level 12",L13:"Fixed level 13"};
      const values = forecasts.map(test => [labels[test.middle_chart],test.predicted_MeV.toFixed(5),
        ...["A","B"].map(lab => {
          const reading = test.held_travel[lab];
          return intervalText([reading.estimated_MeV,...reading.interval],5);
        })]);
      result += para("Set the terminal tag to " + Math.round(1000 * r.forwardAnchor) +
        " keV. The two independent travel measurements weigh the middle tag in MeV.") +
        dataTable(["Middle reference","Predicted MeV","Observer A","Observer B"],values);
      if (r.locatedDaughters.A[chart]) {
        const settings = [["common","Common analyzer"],["permuted_selector","Selector permuted"],
          ["common_turn","Every tag receives the same turn"]];
        const returns = settings.map(([mode,label]) => [label,...["A","B"].map(lab => {
          const [low,value,high] = r.locatedDaughters[lab][chart][mode];
          return intervalText([value,low,high],6);
        })]);
        result += para("Four-tick position readings weigh a localized daughter. The terminal anchor stays at 511 keV as the receiver changes.") +
          dataTable(["Receiver on the arrived stocks","Observer A · MeV","Observer B · MeV"],returns);
      }
    }
    $("#meter-readings").innerHTML = result;
    return;
  }
  if (r.bondBench) {
    const labs = r.bondBench[$("#bond-level").value];
    const source = $("#bond-source").value, service = $("#bond-service").value;
    const rows = [["AB","Original pair"],["BC","Neighbouring pair"],["CD","Distant pair"]].map(([pair,label]) =>
      [label + " (" + pair + ")",...labs.map(lab => lab[source][service][pair].odd_weight.toFixed(5))]);
    $("#meter-readings").innerHTML = dataTable(["Inferred exchange-odd weight","Lab A","Lab B"],rows) +
      para("At each pair, the two endpoint readers compare local labels in four common bases. The simultaneous counting uncertainty is ±" +
        r.bondError.toFixed(5) + ". A lower bound above 0.5 certifies a pair that independent or classically correlated preparations cannot produce.");
    return;
  }
  if (r.rolePanels) {
    const [arm,chart,mesh] = $("#role-setting").value.split("/");
    const duration = Number($("#role-duration").value);
    const labs = r.rolePanels.filter(p => p.arm === arm && p.chart === chart && p.mesh === Number(mesh) && p.duration === duration)
      .sort((a,b) => a.lab.localeCompare(b.lab));
    const rows = [["Allowed orders (terminal first)",...labs.map(p => p.compatible_orders.length === 1 ?
      p.compatible_orders[0].join(", ") : p.compatible_orders.length + " possible")]];
    for (const [index, c] of labs[0].comparisons.entries()) {
      rows.push(["Tag " + c.pair.join(" → ") + " minus reverse", ...labs.map(p =>
        p.comparisons[index].difference.map(x => (100*x).toFixed(2)).join(" to ") + " pp")]);
    }
    if (arm === "matched_return" && mesh === "64") {
      rows.push(["Selected tag recoil (MeV/c²)", ...labs.map(p => r.roleRecoil[chart][p.lab].recoil_MeV_c2.toFixed(5))]);
    }
    const counts = labs[0].comparisons.map(({pair:[i,j]}) => ["Tag " + i + " → " + j + " / reverse",
      ...labs.map(p => [p.resolved_counts[i][j],p.resolved_counts[j][i]].map(x=>x.toLocaleString()).join(" / "))]);
    counts.push(["Unknown endpoints for tags 0, 1, 2",...labs.map(p=>p.unknown.map(x=>x.toLocaleString()).join(" / "))]);
    counts.push(["Original launches per tag",...labs.map(p=>p.trials_per_tag.toLocaleString())]);
    $("#meter-readings").innerHTML = dataTable(["Detector comparison","Station A","Station B"],rows) +
      para("Intervals give the forward probability minus its reverse in percentage points, allowing every unknown endpoint to hide a reverse event. An interval wholly above or below zero resolves a direction.") +
      '<details><summary>Original detector counts</summary>' + dataTable(["Terminal records","Station A","Station B"],counts) + '</details>';
    return;
  }
  if (r.chargeRanks) {
    const port = Number($("#charge-port").value), menu = $("#charge-services").value;
    const reads = r.chargeRanks.map(lab => lab[port][menu]);
    const rows = [
      ["Resolved changing directions",...reads.map(x=>x.rank_lower)],
      ["Maximum number of conserved directions",...reads.map(x=>36-x.rank_lower)],
      ["Smallest resolved singular value",...reads.map(x=>x.least_resolved.toFixed(6))],
      ["Simultaneous counting error bound",...reads.map(x=>x.spectral_error.toFixed(6))]];
    $("#meter-readings").innerHTML = dataTable(["Tomography","Station A","Station B"],rows);
    return;
  }
  if (r.liveField) {
    const reads = r.liveField[$("#field-level").value], arm = $("#field-host").value, phase = $("#field-phase").value;
    const rows = [
      ["Two-source response determinant",...reads.map(lab=>lab[arm].determinant_interval.map(x=>x.toExponential(4)).join(" to "))],
      ["Largest click-rate error predicted from booked repairs",...reads.map(lab=>lab[arm].max_abs_clamp_forecast_error.toExponential(4))],
      ["Separate phase test · cosine contrast",...reads.map(lab=>lab.phase[phase].cosine_contrast.toFixed(7))],
      ["Separate phase test · sine contrast",...reads.map(lab=>lab.phase[phase].sine_contrast.toFixed(7))]];
    $("#meter-readings").innerHTML = dataTable(["Remote measurement","Station A","Station B"],rows);
    return;
  }
  if (r.wTransfer) {
    const arm=$("#w-service").value, prep=$("#w-input").value;
    const reads=r.wTransfer.map(lab=>lab[arm][prep]);
    const rows=[["opposite_transfer","Exchange of opposite labels"],["total_charge_changed","Total assigned charge changed"],
      ["both_labels_flipped","Both endpoint labels flipped"],["outside","Outside the selected labels"]].map(([key,label])=>
      [label,...reads.map(s=>s[key]===null ? "Initial labels equal" : intervalText(s[key],6))]);
    if (reads[0].timeout) rows.push(["Reached 96-tick deadline",...reads.map(s=>intervalText(s.timeout,6))]);
    $("#meter-readings").innerHTML=dataTable(["Probability per launch","Station A · interval","Station B · interval"],rows);
    return;
  }
  if (r.zScans) {
    const arm=$("#z-source").value, frequency=$("#z-frequency").value, receiver=$("#z-receiver").value;
    const reads = r.zScans.map(lab=>lab[arm][frequency][receiver]);
    const rows=["Neutral left-handed source","Charged left-handed source","Charged right-handed source"].map((label,i)=>
      [label,...reads.map(lab=>intervalText(lab.absorption_by_source[i],8))]);
    rows.push(["Charged left–right asymmetry",...reads.map(lab=>lab.left_right===null ? "Unresolved · zero absorption" : intervalText(lab.left_right,6))]);
    $("#meter-readings").innerHTML=dataTable(["Absorption and asymmetry","Station A · interval","Station B · interval"],rows);
    return;
  }
  if (r.optics) {
    const port = $("#optical-port").value, probe = $("#optical-probe").value;
    const scans = r.optics.map(lab => lab[port].scans[probe]);
    const rows = [
      ["Brightest setting · reflected / original starts",...scans.map(s=>num(s.brightest_reflected)+" / "+num(s.brightest_original_starts))],
      ["Momentum transferred (chart units)",...scans.map(s=>s.recoil_momentum.toFixed(5))],
      ["Energy transferred (chart units)",...scans.map(s=>intervalText(s.energy_transfer))],
      ["Finite recoil mass (chart units)",...scans.map(s=>intervalText(s.finite_mass))]];
    $("#meter-readings").innerHTML = dataTable(["Optical record","Station A","Station B"],rows) +
      para("The source word had " + r.optics[0][port].bookings + " active services. The frequency scan measures the target indirectly from the probe spectrum.");
    return;
  }
  if (r.impulses) {
    const source=$("#charge-source").value, contact=$("#charge-contact").value;
    const meters=r.impulses.map(lab=>lab[source][contact]);
    const rows=[["momentum","Signed momentum per reference impulse"],["work_odd","Signed impulse from kinetic work"],["work_even","Squared impulse from kinetic work"],["impulse_variance","Variance of the inferred impulse"]]
      .map(([k,label])=>[label,...meters.map(lab=>intervalText(lab[k],4))]);
    $("#meter-readings").innerHTML = dataTable(["Material force readout","Station A · interval","Station B · interval"],rows) +
      para("One marked-source impulse calibrates the unit. The contact-off arm measures both meters at zero force.");
    return;
  }
  if (r.colourRuns) {
    const menu = $("#colour-menu").value, contrast = $("#colour-exposure").value;
    const labels = [["all_eight","Eight-template mean"],["antisymmetric","Antisymmetric triplet"],["symmetric","Symmetric traceless five"],["mixed","Held coherent combination"],["trace","Trace singlet"],
      ...Array.from({length:8},(_,n) => ["g"+(n+1),"g"+(n+1)])];
    $("#meter-readings").innerHTML = dataTable(["Response / fundamental","Station A · 99% interval","Station B · 99% interval"],
      labels.map(([key,label]) => [label,...r.colourRuns.map(lab => intervalText(lab[contrast][menu][key],4))]));
    return;
  }
  const level = $("#radius-level").value, origin = $("#radius-origin").value, target = $("#radius-target").value;
  const stations = r.radii.map(lab => lab.levels[level][origin][target]);
  const readings = [["wave0","Charge at zero momentum (material units)"],["radius","Signed mean-square radius (edge²)"],["wave1","Signed amplitude at one inverse edge"],
    ["counts1","Forward probability at one inverse edge"],["counts2","Forward probability at two inverse edges"]];
  const table = readings.map(([key,label])=>[label,...stations.map(lab=>intervalText(lab.readouts[key].reading))]);
  if (level === "13") table.push(["Signed radius after level-12 proton calibration (fm²)",...r.radii.map(lab=>intervalText(lab.fm2[origin][target].fm2))]);
  let markup = dataTable(["Quantity","Station A · 99% interval","Station B · 99% interval"],table) +
    para(stations[0].cells + " of " + stations[0].offered + " fixed cells contributed an eligible face. Each calibrated field probe is applied to a fresh replay.");
  if (target === "proton") {
    const results = r.points[level]["3"];
    markup += dataTable(["Paired forward excess at 3 inverse edges","Station A","Station B"],
      [["face","Charged face"],["displaced_point","Point on a vertex"],["central_point","Point at centre"]].map(([k,name])=>[name,...results[k].map(lab=>intervalText(lab.excess))])) +
      para("These pairs share an orientation and use the face centroid. The independently scrambled pair supplies the reference probability.");
  }
  $("#meter-readings").innerHTML = markup;
}

function renderProperties(r) {
  const measured = db.properties[r.id];
  const colour = r.family === "Quarks" ? "triplet (antiquark: antitriplet)" : r.id === "gluon" ? "octet" : "singlet";
  const body = section("Measured on the candidate sources", dataTable(["Property", "Observer record and scope"],
    [...propertyFields.map(([field, label]) => [label, measured[field]]), ["Energy readout", db.metrology.findings[r.id].energy]]));
  const familyColumn = {e:1, mu:2, tau:3}[r.id];
  const familyMasses = familyColumn ? section("Mass after an independent muon calibration",
    para("The role is selected by its recorded daughters in the supplied charged family. The unit is fixed once on level 12.") +
    dataTable(["Address preparation", "Lab A / B (MeV/c²)"], db.reverseMass.cyclic_rows.map((row) => [row[0], row[familyColumn]])) +
    para("The same material gave two or three frequencies depending on when observers recorded address equality. These masses apply to the selected comparison schedule.") +
    link("hypotheses", "charged_spectrum", "Change the address measurement") + link("masses", "reverse", "Independent Z calibration")) : "";
  const components = (measured.components || []).map((component) => {
    return '<details class="component"><summary>' + esc(component.label) + '</summary>' +
      dataTable(["Property", "Measured channel"], propertyFields.map(([key, label]) => [label, component[key]])) + '</details>';
  }).join("");
  return header(r.group, r.label, ["SM target charge " + r.SM_charge_in_e + " e", "SM target spin " + r.SM_spin,
    "SM target colour " + colour], db.assignments[r.id].observable, r.sym) + '<div class="detail-body">' + body +
    section("Candidate assessment",para(db.metrology.findings[r.id].assessment)) + familyMasses + continuumReference(r.id) + meterLinks([r.id]) + (components ? section("Individual components", components) : '') +
    section("Tests of competing explanations", hypothesisLinks(r.id)) +
    section("What would fix the assignment", para(measured.remaining)) +
    section("Evidence", link("particles", r.id, "Particle assignment") + link("masses", r.id, "Mass comparisons") +
    (r.id === "e" ? link("masses", "reverse", "Independent electron-mass calibration") : "") + sourceLinks(measured.sources)) + '</div>';
}
function hypothesisLinks(id) {
  return '<div class="links">' + db.hypotheses.filter((h) => h.targets.includes(id))
    .map((h) => link("hypotheses", h.key, h.question)).join("") + '</div>';
}
function renderHypothesis(r) {
  const targets = r.targets.map((id) => link("properties", id, entry("properties", id).label)).join("");
  const related = db.hypotheses.filter((h) => h.key !== r.key && (h.shared !== r.shared || h.family === r.family) &&
    h.targets.some((id) => r.targets.includes(id)));
  const controls = r.recurrence ? section("Local returns by exposure",
    '<div class="level"><label for="recurrence-exposure">Repetitions of the booked word</label><select id="recurrence-exposure">' +
    Object.keys(r.recurrence).map((n) => '<option' + (n === "12" ? ' selected' : '') + '>' + esc(n) + '</option>').join("") +
    '</select></div><div id="recurrence-chart" aria-live="polite"></div>') : "";
  return header(r.group, r.title, [], r.question) + '<div class="detail-body">' +
    section("Competing predictions", '<ul>' + r.alternatives.map((s) => '<li>' + esc(s) + '</li>').join("") + '</ul>') +
    section("What the observers measured", para(r.readout)) +
    section("Result", para(r.result)) + controls + (r.frames ? framePanel(r) : "") + section("What follows", para(r.implication)) +
    section("Experimental scope", para(r.scope)) + section("Open measurement", para(r.remaining)) +
    section("Related tests", '<div class="links">' + related.map((h) => link("hypotheses", h.key, h.title)).join("") + '</div>') +
    section("Particle properties", '<div class="links">' + targets + '</div>') + section("Evidence", sourceLinks(r.sources)) + '</div>';
}
function framePanel(r) {
  return section("Which names can the observers distinguish?",
    '<div class="mass-settings"><label>Frame or reference<select id="frame-arm">' +
    [['shared','One hidden orientation across copies'],['independent','Orientation redrawn on each copy'],
      ['registered','Registered source and detector'],['attached','Co-rotating reference ray'],['cycled','Reference ray deliberately rotated'],
      ['free','Independently scrambled reference ray']].map(([k,s]) => '<option value="' + k + '">' + esc(s) + '</option>').join('') +
    '</select></label><label>Copies in the orbit comparison<select id="frame-count">' +
    [1,2,3,4].map((n) => '<option>' + n + '</option>').join('') +
    '</select></label></div><div id="frame-readings" aria-live="polite"></div>') +
    section("Cells where both observers named all eight templates", dataTable(["Physical reference", "Level 12", "Level 13"],
      [["native","Returned sphere material"],["parked","Repair parked"]].map(([key,label]) =>
        [label,...["12","13"].map((level) => {const c = r.referenceCells[level][key]; return (c.all_eight || 0) + " / " + c.cells;})])));
}
function updateFrameReadings(r) {
  const arm = $("#frame-arm").value;
  const counter = $("#frame-count");
  const beacon = ["attached","cycled","free"].includes(arm);
  counter.disabled = beacon;
  if (beacon) counter.value = "3";
  const rows = Array.from({length:8}, (_,i) => {
    const tag = "g" + (i+1);
    const candidates = r.frames.map((lab) => beacon ? lab.beacons[arm === "free" ? "independent" : arm][tag] :
      lab.orbits[arm][tag][Number(counter.value)-1]);
    return [tag, ...candidates.map((names) => names.join(", ") || "Refused")];
  });
  $("#frame-readings").innerHTML = dataTable(["Source after unblinding", "Station A", "Station B"], rows) +
    para(beacon ? "The fourth copy is compared with a physical reference ray. A refusal means no calibrated template fits the complete record." :
      "Each station lists every preparation consistent with its measured calibration at the selected copy count.");
}
function updateRecurrence(r) {
  const cut = r.recurrence[$("#recurrence-exposure").value];
  const outcomes = (label, key) => [label, ...["12", "13"].map((level) => {
    const c = cut[level];
    return key ? [c[key + "_return"] || 0, c[key]] : [(c.active_return || 0) + (c.idle_return || 0), c.active + c.idle];
  })];
  $("#recurrence-chart").innerHTML = bars("Ports with a resolved return in both bases",
    ["Level 12", "Level 13"], [outcomes("All 960 per level", null), outcomes("Active service", "active"), outcomes("Idle service", "idle")],
    "Both stations must resolve a return above 99% in each basis at the selected exposure. Bars show the fraction of each group. A distinctive recurrence also requires a departure at all three other exposures.");
}
function reversePanel(r) {
  const result = db.reverseMass;
  const study = db.terminalNeutralMass;
  const recoil = db.freeRecoilPhase, work = db.singletonWork;
  const chartNames = {L12: "Fixed level 12", L13: "Fixed level 13", independent_charts: "Reoriented addresses"};
  const rows = Object.entries(study.charts).map(([chart, labs]) => {
    const readings = ["A", "B"].map((lab) => labs[lab].neutral_settings.common);
    return [chartNames[chart], ...readings.map((value) =>
      value.mass_MeV_c2.toFixed(4) + " [" + value.mass_interval_MeV_c2.map((x) => x.toFixed(4)).join(", ") + "]"
    )];
  });
  const body = section("Two mass tests on freely formed defects",
    para("The same 18 naturally formed one-mark donors from the level-12 and level-13 windows supplied both experiments. The two stations used fresh copies for each instrument.") +
    dataTable(["Route", "Observer result", "Remaining measurement"], [
      ["Recoil", "The common phase for opposite momenta is smaller than " +
        (Math.ceil(recoil.native_matched_max_even_phase_bound_rad * 1e5) / 1e5) +
        " rad at 99% coverage after one ring offer. The quarter-turn control is visible.",
        "An energy change and a calibrated linear momentum for the same travelling excitation."],
      ["Formation work", "On " + num(work.raw_departures) + " departures, two stores and the residual account for about one internal energy rung. A cold mark of the same charge gives zero.",
        "The energy to create or remove the mark relative to the surrounding material. Moving it preserves an arbitrary energy offset per mark."],
    ]) + sourceLinks(["free_recoil_phase", "singleton_work"])) +
    section("Electron-like daughter against a Z standard",
    para("Each charged station supplies its own recoil gap from signed displacements. Both use the same measured neutral frequency. The conditional conversion assigns that mode the physical Z mass and gives the charged and neutral chart units equal duration.") +
    dataTable(["Charged preparation", "Station A · MeV/c²", "Station B · MeV/c²"], rows) +
    para("The brackets propagate the two experiments’ counting intervals at fixed Z mass (at least 98% simultaneous coverage). Every setting with a resolved positive reference misses the observed electron mass of 0.5110 MeV/c². The guide clocks share their first 99 opportunities. At the later 96-tick neutral stop, the charged replay counts 82 ticks at A and 90 at B.") +
    sourceLinks(["terminal_neutral_standard", "terminal_neutral_data"])) +
    section("Four native sphere candidates", para(result.native) +
    dataTable(["Level-13 port", "Conditional Z-calibrated energy (GeV)", "Counting interval (GeV)"], result.Z_rows)) +
    section("One muon standard, two held lines", para(result.calibration) +
    dataTable(["Sphere address preparation", "Light role A / B (MeV/c²)", "Middle role A / B", "Upper role A / B"], result.cyclic_rows)) +
    section("What the controls establish", para(result.controls) +
    para("Deferring the address comparison left two frequencies. Committing equality on every turn resolved three, and changing the cadence moved the middle line.") +
    link("hypotheses", "charged_spectrum", "Inspect the independent cadence controls")) +
    section("Sources", sourceLinks(["reverse_report","reverse_identity", "reverse_encoding", "reverse_standard","reverse_standard_data","reverse_cyclic_service","reverse_cyclic_service_data"])) ;
  return header(r.group, r.label, [], result.lead, r.sym) + '<div class="detail-body">' + body + '</div>';
}
function restMassPanel(r) {
  const data = db.restMass;
  const last = data.runs.at(-1);
  const field = (v) => v.toFixed(4);
  const rows = data.ports.map((port) => {
    const pair = last.labs.map((lab) => lab.ports[port]);
    return ["Port " + port, pair[0].active_edges.length, pair.map((x) => field(x.stationary.energy)).join(" / "),
      pair.map((x) => field(x.moving[0].finite_rest_mass)).join(" / "),
      pair.map((x) => field(x.calibrated[0].mass_MeV_c2)).join(" / ")];
  });
  let body = section("Weigh a recorded excitation", para("Each lab measures the propagation speed of a zero-turn pulse, reads the kick momentum from the spatial wavelength, and clocks the energy change between moving and resting copies of one selected excitation. A separate comparison with its stationary material host reads its rest energy directly."));
  body += section("Compare a measured kick", massReadoutControls(data));
  body += section("Two laboratories on the finest guide", dataTable(["Level-13 cell 0", "Active bookings", "Standing energy A / B", "Recoil mass A / B", "MeV/c² A / B"], rows) +
    para("The clock and rod units give pulse speed one. Port 1 at the first measured kick sets the electron-mass unit once per lab. Port 10 matches the two-booking workload of port 4. No Standard Model name was used to select the other ports."));
  body += section("What comes from the spherical run", para("The four returned ports and their ordered active seams come from the same archived cell. Repeating the original bookings measures their native standing gaps. The moving tests supply coherent translations and a common weaker booking at each refinement. Some strong, unrefined bookings have negative recoil at small momentum."));
  body += section("Records and proof", sourceLinks(["rest_mass", "rest_mass_data", "rest_theorem"]) + link("masses", "gravity", "Compare the gravitational measurement"));
  return header(r.group, r.label, [], "A kick of known momentum and its measured energy transfer determine the rest mass on a calibrated mass shell. An independent standing measurement tests the result.", r.sym) + '<div class="detail-body">' + body + '</div>';
}
function geometryMassPanel(r) {
  const study = db.gravityMass;
  const body = section("What each observer measured", dataTable(["Experiment", "Result"], study.rows)) +
    section("Which mass the geometry determines", para(study.finding)) +
    section("Measurements and gravity theorem", sourceLinks(["gravity_mass", "gravity_mass_data", "gravity_same", "einstein"]) + link("masses", "recoil", "Compare the rest-mass measurement"));
  return header(r.group, r.label, [], study.lead, r.sym) + '<div class="detail-body">' + body + '</div>';
}
function renderMass(r) {
  if (r.key === "recoil") return restMassPanel(r);
  if (r.key === "reverse") return reversePanel(r);
  if (r.key === "gravity") return geometryMassPanel(r);
  const f = db.mass.families[r.family];
  let body = section("Independent check", para(r.check) + link("masses", "recoil", "How the two observers measure rest mass"));
  body += section("Measurement and calibration", para(f.measurement) + para(f.calibration));
  body += section("Gauge assignment", para(f.gauge) + link("symmetry", "matter", "Compare the multiplets"));
  if (r.id === "e") {
    body += section("Independent physical unit", link("masses", "reverse", "Read the muon- and Z-calibrated tests"));
    body += section("Repair and packet motion", '<figure><img class="record-map" loading="lazy" src="sources/kinetic_plot" alt="The two triplet sectors respond differently to the same booked mismatch. The first sector reverses curvature near the strongest booking."></figure>' + sourceLinks(["kinetic_data", "kinetic_positions"]));
  }
  body += section("Experimental records", sourceLinks([f.study + "_mass", f.study + "_mass_data", "kinetic", "symmetry"]));
  body += continuumReference(r.id) + meterLinks([r.id]) + section("Particle assignment", hrefGroup("particles", [r.id]));
  return header(r.group, r.label, ["Mass comparison"], r.value, r.sym) + `<div class="detail-body">${body}</div>`;
}
function renderSymmetry(r) {
  const table = `<div class="look"><table class="table"><thead><tr><th>Quantity</th><th>Result</th></tr></thead><tbody>${r.rows.map(([label, value]) => `<tr><th scope="row">${esc(label)}</th><td>${esc(value)}</td></tr>`).join("")}</tbody></table></div>`;
  return header(r.group, r.label, [], r.lead, r.sym) +
    `<div class="detail-body">${table}${section("What the measurements establish", para(r.finding))}${section("Measurements and finite results", sourceLinks(r.sources))}</div>`;
}
function renderReadout(r) {
  let html = section("What the observers measured", para(r.what) + measuredChart(r.id));
  if (r.id === "effort" && db.effort) {
    const cohort = db.effort.observer_counts["13"];
    const rows = Object.entries(cohort)
      .map(
        ([name, v]) =>
          `<tr><th scope="row">${name === "vacancy" ? "Isolated vacancy" : "Isolated mark"}</th><td>${num(v.pooled.exposures)}</td><td>${v.mean_active_turns.toFixed(4)}</td><td>${pct(v.pooled.both, v.pooled.exposures)}</td></tr>`,
      )
      .join("");
    html += section(
      "Level-13 minority ports",
      `<div class="look"><table class="table"><thead><tr><th>Record</th><th>Exposures</th><th>Active turns per port</th><th>Both readers clicked</th></tr></thead><tbody>${rows}</tbody></table></div>
      <figure><img class="record-map" loading="lazy" src="sources/effort_plot" alt="Two-reader coincidence rates at zero through five active repairs on isolated marks and vacancies"><figcaption>Points show level-13 records with simultaneous 99% counting intervals. Lines give the finite registered prediction conditional on the active count.</figcaption></figure>`,
    );
  }
  if (r.id === "boundary")
    html += section("Interior coincidences by sphere", levelControl() + boundaryEvidence());
  if (r.id === "joint") {
    const labs = db.survey.joined_internal_records.certified_groups;
    html += section(
      "Certified groups",
      para(
        "The two observers resolved group sizes " +
          [...new Set(labs.map((l) => l.ports.length))].sort((a, b) => a - b).join(", ") +
          ". The smallest recorded joint lower fidelity bound across these lots was " +
          Math.min(...labs.map((l) => l.fidelity_lower_bound_both_readers)).toFixed(5) +
          ".",
      ),
    );
  }
  html += `<div class="section two">${box("Control or alternative", r.control)}${box("What follows", r.reach)}</div>`;
  if (r.shapes.length)
    html += section(
      "Associated sector records",
      para(
        r.id === "boundary"
          ? "The measured sphere record has this whole-cell word."
          : "These words describe the material or sector support in the cited preparations. Selecting a word opens its independently measured sphere population.",
      ) + hrefGroup("defects", r.shapes),
    );
  if (r.id === "face")
    html += section(
      "Compatible sphere faces",
      para(
        "A face with one or two marks supplies the sector part of the corresponding prepared-face test. The shape inspector lists eligible addresses among its twenty triangles. Testing their joint internal tags requires the four-basis witness.",
      ) + `<div class="links">${eligibleFace(1)}${eligibleFace(2)}</div>`,
    );
  if (r.targets.length) html += section("Particle hypotheses", hrefGroup("particles", r.targets));
  if (r.id === "boundary")
    html += section(
      "Measured sky",
      `<details><summary>Gateway coincidence map and spatial controls</summary><a href="sources/map" target="_blank" rel="noopener"><img class="record-map" loading="lazy" src="sources/map" alt="Level-13 measured gateway coincidences, level-12 prediction and two spatial recurrence comparisons"></a></details>`,
    );
  html += section("Experimental sources", sourceLinks(r.sources));
  return (
    header(r.group, r.name, ["Observer readout"], r.short, r.sym) +
    `<div class="detail-body">${html}</div>`
  );
}
function renderDefect(s) {
  const current = s.levels[level],
    orbits = Object.entries(current.port_orbits).sort((a, b) => parseInt(a[0]) - parseInt(b[0]));
  const word = s.word,
    marks = s.marked_ports,
    geo = s.face_marks;
  const related = readouts.filter((r) => r.shapes.includes(word));
  if (marks >= 2 && marks <= 10 && !related.some((r) => r.id === "multiple"))
    related.push(readouts.find((r) => r.id === "multiple"));
  const counts = [0, 1, 2, 3].map((k) => geo.filter((v) => v === k).length);
  const rows = orbits
    .map(
      ([ports, [n, a, b, ab]]) =>
        `<tr><th scope="row">${ports.replaceAll(",", ", ")}</th><td>${num(n)}</td><td>${num(a)}<br><small>${pct(a, n)}</small></td><td>${num(b)}<br><small>${pct(b, n)}</small></td><td>${num(ab)}<br><small>${pct(ab, a)}</small></td></tr>`,
    )
    .join("");
  const chart = `<div class="shape-over"><figure><canvas class="shape-diagram" id="shape-cell" role="img" aria-label="Cell with marked ports ${[...word].flatMap((v, i) => (v === "1" ? [i] : [])).join(", ") || "none"}"></canvas><figcaption>Filled nodes read 1. Port 0 is the leftmost bit.</figcaption></figure><dl class="facts">${[
    ["Sphere cells with this shape", num(current.cells)],
    ["Marked ports", marks + " / 12"],
    ["Distinct orientations", s.orbit_size],
    ["Unlike-sector seams", s.unlike + " / 30"],
    ["Inequivalent port roles", orbits.length],
    ["Resolving aperture¹", s.aperture + " port" + (s.aperture === 1 ? "" : "s")],
  ]
    .map(([k, v]) => `<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`)
    .join("")}</dl></div>`;
  let body = section(
    "Shape and population",
    levelControl() +
      chart +
      `<p class="note">¹ Smallest joint aperture width distinguishing this shape with hidden orientation in the registered sector survey.</p>`,
  );
  if (current.active_seams !== undefined) {
    body += section(
      "Repair effort in this shape",
      para(
        `Observers booked ${num(current.active_seams)} nonzero internal turns among ${num(30 * current.cells)} seam visits at the first sweep (${pct(current.active_seams, 30 * current.cells)}). Each booked turn follows a negative public AB sign.`,
      ) + hrefGroup("excitations", ["effort"]),
    );
  }
  body += section(
    "Polarization by port role",
    `<p>Each row pools ports related by a rotation preserving this word. Both readers test separate stocks at the same public history.</p>${current.cells ? "" : '<p class="callout">This shape has zero exposures at this level. Its readout rates are undefined.</p>'}<div class="look"><table class="table role-table"><thead><tr><th scope="col">Port labels</th><th scope="col">Exposures</th><th scope="col">Both at first cut</th><th scope="col">Both at second cut</th><th scope="col">Both at both cuts</th></tr></thead><tbody>${rows}</tbody></table></div><p class="note table-note">First- and second-cut percentages use all exposures. The last percentage is recurrence given a first-cut coincidence. A dash means the denominator is zero.</p>`,
  );
  if (marks === 0)
    body += section(
      "Boundary-induced polarization",
      boundaryEvidence() + hrefGroup("excitations", ["boundary"]),
    );
  if (related.length)
    body += section(
      "Readouts with related sector support",
      para(
        "These links identify measured readouts or example preparations. The population table above counts polarization coincidences for this shape.",
      ) +
        hrefGroup(
          "excitations",
          related.map((r) => r.id),
        ),
    );
  body += section(
    "Face patterns and nucleon candidates",
    para(
      `Of this cell’s 20 faces, ${counts[1]} have one marked port and ${counts[2]} have two. The prepared neutron-like face uses one mark and the proton-like face uses two against the one-mark material reference.`,
    ) +
      (counts[1] || counts[2]
        ? para(
            "A matching face is an address for a joint internal test. The sphere detectors measured sector and polarization and supply no face entanglement or binding counts.",
          ) +
          hrefGroup("excitations", ["face"]) +
          hrefGroup("particles", [...(counts[1] ? ["neutron"] : []), ...(counts[2] ? ["proton"] : [])])
        : para("This word has no face with either of those two mark counts.")),
  );
  if (counts[1] || counts[2]) {
    const addresses = [1, 2]
      .filter((m) => counts[m])
      .map(
        (m) =>
          `<p><strong>${m === 1 ? "One" : "Two"} marked</strong> · ${db.faces
            .filter((f, i) => geo[i] === m)
            .map((f) => "(" + f.join(", ") + ")")
            .join(" · ")}</p>`,
      )
      .join("");
    body += `<section class="section"><details><summary>Eligible face addresses in this chart</summary>${addresses}</details></section>`;
  }
  body += section(
    "Experimental sources",
    sourceLinks(["patterns", "shapes", "formation", ...(marks === 0 ? ["intervention"] : [])]),
  );
  return (
    header(
      "Protected sector shape",
      word,
      [shapeLabel(word), levelLabel()],
      "A rotation class of twelve committed sector readings.",
    ) + `<div class="detail-body">${body}</div>`
  );
}
function levelLabel() {
  return "Level " + level;
}
function renderForce(f) {
  let body = section("What the observers measured", para(f.what) + hrefGroup("excitations", f.readouts));
  if (f.id === "gravity") {
    body += section("Mass from volume and clocks", para(db.gravityMass.lead) +
      para("Two rulers yield opposite fixed-volume area changes on the same held entropy variation. An independent probe also resolves a change in reception at the overlap source. The finite Einstein implication needs an ordinary-matter stress calibration and a common proper geometry for those readings.") +
      link("masses", "gravity", "Read the geometry measurements") + sourceLinks(["gravity_chain"]));
  }
  body += section("Finite implication and its domain", para(f.theorem));
  const mediatorEvidence = [...new Set(f.targets.map(particleMapping))];
  for (const mapping of mediatorEvidence) {
    body += section(mapping.name + " candidate evidence", mappingEvidence(mapping));
  }
  body += section("What would establish this force", para(f.test));
  if (f.targets.length) body += section("Mediator candidates", hrefGroup("particles", f.targets)) + meterLinks(f.targets);
  body += section(
    "Particles and probes in the target theory",
    para(f.coupling) + (f.responders.length ? hrefGroup("particles", f.responders) : ""),
  );
  body += section(
    "Experimental and theorem sources",
    sourceLinks(f.sources) +
      `<a class="link-line" href="https://home.cern/science/physics/standard-model" target="_blank" rel="noopener">CERN interaction reference</a>`,
  );
  return (
    header(f.group + " · interaction assignment open", f.name, [f.symmetry], f.mediator, f.sym) +
    `<div class="detail-body">${body}</div>`
  );
}

function canonical(raw) {
  if (!/^[01]{12}$/.test(raw)) return null;
  return db.lookup[parseInt([...raw].reverse().join(""), 2)];
}
function matching() {
  const query = clean(filters[page].q),
    group = filters[page].group;
  const word = page === "defects" && canonical(query);
  return items[page].filter((item) => {
    if (group && item.group !== group) return false;
    if (
      page === "defects" &&
      filters.defects.face &&
      !item.face_marks.includes(Number(filters.defects.face))
    )
      return false;
    if (word) return item.key === word;
    return query
      .split(/\s+/)
      .every((term) => clean([item.label, item.group, item.alias].join(" ")).includes(term));
  });
}
function sidebar() {
  const [title, description] = tabs[page],
    filter = filters[page];
  let groups = [];
  if (page === "particles" || page === "properties") groups = families;
  if (page === "masses") groups = ["Mass instruments", ...families];
  if (page === "defects") groups = Array.from({ length: 13 }, (_, n) => n + " marked");
  const placeholder = {
    particles: "Name, antiparticle or mode…",
    properties: "Particle, charge, spin or colour…",
    hypotheses: "Family, particle or prediction…",
    measurements: "Instrument, particle or quantity…",
    defects: "12-bit word, pair or vacancy…",
    excitations: "Find a detector or readout…",
    forces: "Find a force or mediator…",
    masses: "Mass instrument, particle or family…",
    symmetry: "Find a symmetry or current…",
  }[page];
  const groupMenu = groups.length
    ? `<select id="group" aria-label="${page === "defects" ? "Number of marked ports" : "Particle family"}">
    <option value="">${page === "defects" ? "Any mark count" : "All families"}</option>
    ${groups.map((g) => `<option ${g === filter.group ? "selected" : ""} value="${esc(g)}">${esc(g)}</option>`).join("")}</select>`
    : "";
  const faceMenu =
    page === "defects"
      ? `<select id="face" aria-label="Face eligibility"><option value="">Any face</option>
    <option value="1" ${filter.face === "1" ? "selected" : ""}>One-mark face</option>
    <option value="2" ${filter.face === "2" ? "selected" : ""}>Two-mark face</option></select>`
      : "";
  return `<aside class="side" aria-labelledby="section-title">
    <h2 id="section-title">${title}</h2><p class="side-sub">${description}</p>
    <div class="filter ${page === "defects" ? "shape-filters" : ""}"><label class="search-wrap">
      <span class="sr-only">Search ${page}</span><svg viewBox="0 0 20 20" fill="none" aria-hidden="true"><circle cx="8" cy="8" r="5.5" stroke-width="1.8"/><path d="m12.3 12.3 4.4 4.4" stroke-width="1.8"/></svg>
      <input id="search" type="search" autocomplete="off" spellcheck="false" placeholder="${placeholder}" value="${esc(filter.q)}"></label>
      ${groupMenu}${faceMenu}</div>
    <p class="result-count" id="result-count" role="status"></p><nav class="entries" aria-label="${esc(title)}" id="entries"></nav>
    <a class="phone-jump" href="#catalogue" id="jump">Read selected entry</a></aside>`;
}
function drawList(matches) {
  const groups = new Map();
  for (const r of matches) {
    if (!groups.has(r.group)) groups.set(r.group, []);
    groups.get(r.group).push(r);
  }
  const countLabel = matches.length === 1 ? roleTitle[page] : (page === "symmetry" ? "studies" : page === "masses" ? "entries" : roleTitle[page] + "s");
  $("#result-count").textContent =
    matches.length +
    " " +
    countLabel +
    (page === "defects" &&
    canonical(filters[page].q.trim()) !== null &&
    canonical(filters[page].q.trim()) !== filters[page].q.trim()
      ? " · rotated to representative"
      : "");
  $("#entries").innerHTML =
    [...groups]
      .map(
        ([g, rows]) =>
          `<h3>${esc(g)}</h3>${rows
            .map((r) => {
              const tag = page === "particles" && ["photon", "gluon"].includes(r.key) ? "Massless" : "";
              return `<a class="item" data-key="${esc(r.key)}" href="${esc(itemLocation(r.key))}" ${selected === r.key ? 'aria-current="true"' : ""}>${r.sym ? `<span class="sym" aria-hidden="true">${esc(r.sym)}</span>` : ""}<span class="${page === "defects" ? "bit-str" : ""}">${esc(r.label)}</span>${tag ? `<span class="entry-aux">${tag}</span>` : ""}</a>`;
            })
            .join("")}`,
      )
      .join("") ||
    `<p class="empty">No matches. <button class="reset" id="clear">Clear filters</button></p>`;
  $("#clear")?.addEventListener("click", () => {
    filters[page] = { q: "", group: "" };
    $("#search").value = "";
    if ($("#group")) $("#group").value = "";
    if ($("#face")) $("#face").value = "";
    filterChanged();
    $("#search").focus();
  });
}
function showDetail() {
  const r = entry(page, selected);
  const node = $("#detail");
  if (!r) {
    node.hidden = true;
    return;
  }
  node.hidden = false;
  node.innerHTML = {
    particles: renderParticle,
    properties: renderProperties,
    hypotheses: renderHypothesis,
    measurements: renderMeasurement,
    excitations: renderReadout,
    defects: renderDefect,
    forces: renderForce,
    masses: renderMass,
    symmetry: renderSymmetry,
  }[page](r);
  $("#level")?.addEventListener("change", (event) => {
    level = event.target.value;
    storeLocation();
    drawList(matching());
    showDetail();
    $("#level")?.focus({ preventScroll: true });
  });
  if ($("#mass-source")) {
    $("#mass-source").addEventListener("change", updateMassReadout);
    $("#mass-reader").addEventListener("change", updateMassReadout);
    updateMassReadout();
  }
  if ($("#recurrence-exposure")) {
    $("#recurrence-exposure").addEventListener("change", () => updateRecurrence(r));
    updateRecurrence(r);
  }
  if ($("#meter-readings")) {
    node.querySelectorAll(".mass-settings select").forEach((picker) => picker.addEventListener("change", () => updateMeter(r)));
    updateMeter(r);
  }
  if ($("#frame-arm")) {
    $("#frame-arm").addEventListener("change", () => updateFrameReadings(r));
    $("#frame-count").addEventListener("change", () => updateFrameReadings(r));
    updateFrameReadings(r);
  }
  if ($("#shape-cell")) paintCell($("#shape-cell"), r.word, false);
  document.title = r.label + " · Mamenas–Visser observer atlas";
}
function itemLocation(id) {
  const suffix = id ? "/" + encodeURIComponent(id) : "";
  const params = new URLSearchParams();
  if ((page === "defects" || (page === "excitations" && id === "boundary")) && level !== "13")
    params.set("level", level);
  if (page === "defects" && filters.defects.face) params.set("face", filters.defects.face);
  return "#" + page + suffix + (params.size ? "?" + params : "");
}
function storeLocation() {
  history.replaceState(null, "", itemLocation(selected));
}
function filterChanged() {
  const matches = matching();
  if (!matches.some((r) => r.key === selected)) selected = matches[0]?.key || "";
  drawList(matches);
  showDetail();
  storeLocation();
}
function route() {
  const [fragment, params = ""] = location.hash.slice(1).split("?");
  let [next, key] = fragment.split("/");
  if (!Object.hasOwn(tabs, next)) next = "particles";
  const options = new URLSearchParams(params);
  const requested = options.get("level");
  if (requested && Object.hasOwn(db.levels, requested)) level = requested;
  else if (next === "defects" || (next === "excitations" && key === "boundary")) level = "13";
  if (next === "defects") {
    filters.defects.face = ["1", "2"].includes(options.get("face")) ? options.get("face") : "";
    if (key) key = canonical(key) || key;
  }
  const previousPage = page,
    oldScroll = $("#entries")?.scrollTop || 0;
  page = next;
  if (key && entry(page, key) && !matching().some((r) => r.key === key)) {
    filters[page] = { q: "", group: "", face: filters[page].face };
  }
  const matches = matching();
  selected = key && matches.some((r) => r.key === key) ? key : matches[0]?.key || "";
  document.querySelectorAll("[data-tab]").forEach((a) => {
    const current = a.dataset.tab === page;
    if (current) a.setAttribute("aria-current", "page");
    else a.removeAttribute("aria-current");
    a.querySelector("span").textContent = items[a.dataset.tab].length;
  });
  $("#workspace").innerHTML =
    `<div class="layout">${sidebar()}<article class="detail" id="detail" tabindex="-1" aria-labelledby="entry-title"></article></div>`;
  drawList(matches);
  showDetail();
  const list = $("#entries");
  list.scrollTop = previousPage === page ? oldScroll : 0;
  const active = list.querySelector("[aria-current]");
  if (active) {
    const a = active.getBoundingClientRect(),
      b = list.getBoundingClientRect();
    if (a.top < b.top || a.bottom > b.bottom)
      list.scrollTop += a.top - b.top - (list.clientHeight - a.height) / 2;
  }
  $("#search").addEventListener("input", (e) => {
    filters[page].q = e.target.value;
    filterChanged();
  });
  $("#group")?.addEventListener("change", (e) => {
    filters[page].group = e.target.value;
    filterChanged();
  });
  $("#face")?.addEventListener("change", (e) => {
    filters.defects.face = e.target.value;
    filterChanged();
  });
  $("#jump").addEventListener("click", (e) => {
    e.preventDefault();
    focusDetail();
  });
  storeLocation();
}
function focusDetail() {
  const d = $("#detail");
  if (d && !d.hidden) {
    d.focus({ preventScroll: true });
    d.scrollIntoView({ block: "start" });
  }
}
function paintCell(canvas, word, hero) {
  if (!canvas || !db) return;
  const w = canvas.clientWidth,
    h = canvas.clientHeight;
  if (!w || !h) return;
  const pixel = window.devicePixelRatio || 1;
  canvas.width = Math.round(w * pixel);
  canvas.height = Math.round(h * pixel);
  const ctx = canvas.getContext("2d");
  ctx.scale(pixel, pixel);
  const v = db.vertices,
    norm = (a) => {
      const n = Math.hypot(...a);
      return a.map((x) => x / n);
    };
  const dot = (a, b) => a.reduce((n, x, i) => n + x * b[i], 0);
  const cross = (a, b) => [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];
  const z = norm(v[3].map((x, i) => x + 0.83 * v[8][i] + [0.29, 0.08, -0.21][i]));
  const x = norm(cross([0, 1, 0], z)),
    y = cross(z, x);
  const radius = Math.min(w * 0.38, h * 0.385);
  const points = v.map((coord) => {
    const a = norm(coord);
    return { x: w / 2 + radius * dot(a, x), y: h / 2 - radius * dot(a, y), z: dot(a, z) };
  });
  const edges = db.edges
    .map(([a, b]) => ({ a: points[a], b: points[b] }))
    .sort((a, b) => a.a.z + a.b.z - b.a.z - b.b.z);
  for (const e of edges) {
    const back = e.a.z + e.b.z < 0;
    ctx.beginPath();
    ctx.strokeStyle = back ? "#9ebbb2" : "#416d63";
    ctx.lineWidth = back ? 0.8 : 1.4;
    ctx.setLineDash(back ? [2.5, 2] : []);
    ctx.moveTo(e.a.x, e.a.y);
    ctx.lineTo(e.b.x, e.b.y);
    ctx.stroke();
  }
  ctx.setLineDash([]);
  const pointsByDepth = points.map((p, i) => ({ ...p, i })).sort((a, b) => a.z - b.z);
  for (const p of pointsByDepth) {
    const marked = word?.[p.i] === "1";
    const featured = hero && [3, 8].includes(p.i);
    if (featured) {
      ctx.beginPath();
      ctx.fillStyle = p.i === 3 ? "#2e9a8050" : "#cc7c3050";
      ctx.arc(p.x, p.y, 7, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.beginPath();
    ctx.fillStyle =
      hero && p.i === 8 ? "#9f5b29" : marked || (hero && p.i === 3) ? "#006956" : "#f6fbf9";
    ctx.strokeStyle = "#416b61";
    ctx.lineWidth = 1;
    ctx.arc(p.x, p.y, featured || marked ? 3.9 : 2.7, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();
    if (!hero || (featured && h > 80)) {
      ctx.font = (hero ? "bold " : "") + "11px Menlo, monospace";
      ctx.strokeStyle = "#edf5f2";
      ctx.lineWidth = 2.7;
      ctx.lineJoin = "round";
      ctx.fillStyle = "#1b3938";
      const tx = p.x + (p.x > w / 2 ? 5 : -5),
        ty = p.y + (p.y > h / 2 ? 11 : -4);
      ctx.textAlign = p.x > w / 2 ? "left" : "right";
      ctx.strokeText(String(p.i), tx, ty);
      ctx.fillText(String(p.i), tx, ty);
    }
  }
}
async function start() {
  const r = await fetch("catalogue.json");
  if (!r.ok) throw new Error("HTTP " + r.status);
  db = await r.json();
  items = createIndex();
  route();
  paintCell($("#hero-cell"), null, true);
  window.addEventListener("hashchange", route);
  let frame;
  window.addEventListener("resize", () => {
    cancelAnimationFrame(frame);
    frame = requestAnimationFrame(() => {
      paintCell($("#hero-cell"), null, true);
      if (page === "defects") paintCell($("#shape-cell"), selected, false);
    });
  });
  document.addEventListener("click", (e) => {
    const a = e.target.closest("a[href]");
    if (!a || e.ctrlKey || e.metaKey || e.altKey || e.shiftKey) return;
    if (a.classList.contains("skip")) {
      e.preventDefault();
      $("#catalogue").focus();
      return;
    }
    if (a.classList.contains("item") && matchMedia("(max-width:710px)").matches) {
      if (a.hash === location.hash) focusDetail();
      else window.addEventListener("hashchange", focusDetail, { once: true });
    }
  });
}
start().catch((error) => {
  $("#workspace").textContent =
    "The local experiment records could not be loaded. Reload this page after restarting the atlas server. " +
    error.message;
});
