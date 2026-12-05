//! Recognition for gated capacitors, marked junctions and bipolar devices.

use super::{DeviceTerminal, ExtractedDevices};
use crate::bulk::{index_rects, indexed_overlap};
use crate::connectivity::{ConductorShape, ConnectedLayout, Dsu};
use crate::poly::{exposed_boundary_edges, intersect_rects, subtract_rect_sets, union_rects};
use crate::spatial::RectIndex;
use rustrcx_core::geom::Rect;
use rustrcx_formats::spice::SpiceDevice;
use rustrcx_profile::{BipolarRule, ConductorKind, GdsLayerPair, MosCapRule, ProcessStack};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy)]
pub(super) struct CapChannel<'a> {
    rule: &'a MosCapRule,
    active: usize,
    body: Rect,
    domain: Rect,
    width: i64,
    length: i64,
}

fn mask(layout: &ConnectedLayout, id: GdsLayerPair) -> &[Rect] {
    layout.extended_masks.get(&id).map_or(&[], Vec::as_slice)
}

fn layer(layout: &ConnectedLayout, li: usize) -> impl Iterator<Item = &ConductorShape> {
    layout
        .shapes_by_layer
        .get(li)
        .into_iter()
        .flatten()
        .map(|&id| &layout.shapes[id as usize])
}

fn shape_index(layout: &ConnectedLayout, li: usize) -> RectIndex {
    RectIndex::new(layer(layout, li).map(|s| (s.id, s.rect)))
}

/// Pick the largest geometric overlap, with stable source geometry as tiebreaker.
fn best_shape<'a>(
    layout: &'a ConnectedLayout,
    index: &RectIndex,
    r: Rect,
    accept: impl Fn(&ConductorShape) -> bool,
) -> Option<&'a ConductorShape> {
    let mut best = None;
    index.visit(r, |id| {
        let s = &layout.shapes[id as usize];
        if let Some(intersection) = s.rect.intersection(r)
            && accept(s)
        {
            let score = (intersection.area_u128(), std::cmp::Reverse(id));
            if best.is_none_or(|b| score > b) {
                best = Some(score);
            }
        }
        true
    });
    best.map(|(_, id)| &layout.shapes[id.0 as usize])
}

pub(super) fn find_caps<'a>(
    layout: &ConnectedLayout,
    stack: &'a ProcessStack,
) -> BTreeMap<Rect, CapChannel<'a>> {
    let mut caps = BTreeMap::new();
    let r = &stack.devices;
    let (Some(diff), Some(poly)) = (r.diff_layer, r.poly_layer) else {
        return caps;
    };
    for rule in &r.extended.mos_caps {
        let active = if rule.tap_active {
            let Some(tap) = r.tap_layer else { continue };
            tap
        } else {
            diff
        };
        let domains: Vec<_> = layout
            .cap_domains
            .iter()
            .filter(|(_, l)| {
                rule.label
                    .as_ref()
                    .is_some_and(|s| s.eq_ignore_ascii_case(l.trim()))
            })
            .map(|(r, _)| *r)
            .collect();
        let marker = rule.marker.map_or(&[][..], |m| mask(layout, m));
        if rule.marker.is_some() && marker.is_empty() || rule.label.is_some() && domains.is_empty()
        {
            continue;
        }
        if rule.marker.is_none() && rule.label.is_none() && !rule.tap_active {
            continue;
        }
        let marker_index = index_rects(marker);
        let tap_gates;
        let gates = if rule.tap_active {
            let active_rects: Vec<_> = layer(layout, active).map(|s| s.rect).collect();
            let poly_rects: Vec<_> = layer(layout, poly).map(|s| s.rect).collect();
            tap_gates = intersect_rects(&active_rects, &poly_rects);
            &tap_gates
        } else {
            &layout.gate_rects
        };
        let domain_index = index_rects(&domains);
        for &gate in gates {
            if rule.marker.is_some() {
                let mut covered = false;
                marker_index.visit(gate, |i| {
                    covered |= marker[i as usize].intersection(gate) == Some(gate);
                    !covered
                });
                if !covered {
                    continue;
                }
            }
            let domain = if rule.label.is_some() {
                let mut matched = None;
                domain_index.visit(gate, |i| {
                    let r = domains[i as usize];
                    if r.overlaps(gate) {
                        matched = Some(matched.map_or(r, |other: Rect| other.min(r)));
                    }
                    true
                });
                let Some(domain) = matched else { continue };
                domain
            } else {
                gate
            };
            let in_nwell = layout.wells.nwell_at(gate);
            if rule.in_nwell.is_some_and(|is_nwell| is_nwell != in_nwell) {
                continue;
            }
            caps.entry(gate).or_insert(CapChannel {
                rule,
                active,
                body: gate,
                domain,
                width: gate.width().max(gate.height()),
                length: gate.width().min(gate.height()),
            });
        }
    }
    caps
}

fn terminal(out: &mut ExtractedDevices, pin_idx: u8, s: &ConductorShape, rect: Rect) {
    out.terminals.push(DeviceTerminal {
        device_idx: out.devices.len(),
        pin_idx,
        layer: s.layer,
        shape_id: s.id,
        net: s.net,
        rect,
    });
}

pub(super) fn emit_caps(
    out: &mut ExtractedDevices,
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    caps: BTreeMap<Rect, CapChannel<'_>>,
) {
    if caps.is_empty() {
        return;
    }
    let Some(poly) = stack.devices.poly_layer else {
        return;
    };
    let poly = shape_index(layout, poly);
    let mut active_layers = BTreeMap::new();
    let hv = index_rects(&layout.hv_marker_rects);
    let hvt = index_rects(&layout.hvt_rects);
    let bias = |region: usize| &layout.wells.regions[region];
    let name = |net: u32| layout.nets[net as usize].name.clone();
    let mut banks = BTreeMap::<Rect, Vec<CapChannel<'_>>>::new();
    for cap in caps.into_values() {
        banks.entry(cap.domain).or_default().push(cap);
    }
    for (domain, bank) in banks {
        let cap = bank[0];
        let split_gate = cap.rule.varactor && cap.rule.label.is_some();
        let mut dimensions = BTreeMap::<(i64, i64), u32>::new();
        for entry in &bank {
            *dimensions.entry((entry.width, entry.length)).or_default() += 1;
        }
        let ((width, length), fingers) = dimensions
            .into_iter()
            .max_by_key(|&((w, l), n)| (n, i128::from(w) * i128::from(l)))
            .unwrap();
        let mut gates = BTreeMap::new();
        for entry in &bank {
            if let Some(shape) = best_shape(layout, &poly, entry.body, |_| true) {
                gates.entry(shape.net).or_insert((shape, entry.body));
            }
        }
        let Some((&gate_net, &(gate_shape, gate_body))) = gates.first_key_value() else {
            continue;
        };
        let second = split_gate.then(|| {
            gates
                .iter()
                .nth(1)
                .map_or((gate_net, gate_shape, gate_body), |(&n, &(s, r))| (n, s, r))
        });
        let active = active_layers
            .entry(cap.active)
            .or_insert_with(|| shape_index(layout, cap.active));
        let in_nwell = layout.wells.nwell_at(cap.body);
        let bulk_region = bias(layout.wells.region(cap.body, in_nwell));
        let substrate = bias(0);
        let plate_shape = if cap.rule.separate_plate {
            let area = Rect::new(domain.lx - 1, domain.ly - 1, domain.ux + 1, domain.uy + 1);
            best_shape(layout, active, area, |s| {
                s.net != gate_net && layout.contacted[s.id as usize]
            })
            .or_else(|| best_shape(layout, active, area, |s| s.net != gate_net))
        } else {
            None
        };
        let plate = plate_shape.map_or(bulk_region.net, |s| s.net);
        let p = usize::from(in_nwell);
        let model = if indexed_overlap(&hv, &layout.hv_marker_rects, cap.body)
            || indexed_overlap(&hvt, &layout.hvt_rects, cap.body)
        {
            cap.rule.hv_models.as_ref().unwrap_or(&cap.rule.models)[p].clone()
        } else {
            cap.rule.models[p].clone()
        };
        terminal(out, 0, gate_shape, gate_body);
        if let Some(s) = plate_shape {
            terminal(out, 1, s, s.rect);
        }
        if let Some((_, shape, body)) = second {
            terminal(out, 2, shape, body);
        }
        out.devices.push(SpiceDevice::MosCap {
            name: format!("MOSCAP{}", out.moscap_count),
            gate: name(gate_net),
            plate: name(plate),
            gate_2: second.map(|(n, _, _)| name(n)),
            bulk: cap.rule.substrate_terminal.then(|| name(substrate.net)),
            model,
            fingers: if split_gate { fingers.div_ceil(2) } else { 1 },
            w_um: width as f64 / layout.dbu_per_um,
            l_um: length as f64 / layout.dbu_per_um,
        });
        out.bounds.push(domain);
        out.moscap_count += 1;
        out.varactor_count += usize::from(cap.rule.varactor);
    }
}

fn meets_edge(a: Rect, b: Rect) -> bool {
    a.touches(b) && (a.lx.max(b.lx) < a.ux.min(b.ux) || a.ly.max(b.ly) < a.uy.min(b.uy))
}

pub(super) fn emit_diodes(
    out: &mut ExtractedDevices,
    layout: &ConnectedLayout,
    stack: &ProcessStack,
) {
    let r = &stack.devices;
    let (Some(rules), Some(diff)) = (&r.extended.junction, r.diff_layer) else {
        return;
    };
    let marked: Vec<_> = rules
        .markers
        .iter()
        .flat_map(|&m| mask(layout, m).iter().copied())
        .collect();
    if marked.is_empty() {
        return;
    }
    let marker_index = index_rects(&marked);
    let p_index = index_rects(&layout.p_implant_rects);
    let n_index = index_rects(&layout.n_implant_rects);
    let hv = index_rects(&layout.hv_marker_rects);
    let gate_index = index_rects(&layout.gate_rects);
    let mut pieces = Vec::new();
    for s in layer(layout, diff) {
        if !indexed_overlap(&marker_index, &marked, s.rect) {
            continue;
        }
        let mut gated = false;
        gate_index.visit(s.rect, |i| {
            gated |= meets_edge(s.rect, layout.gate_rects[i as usize]);
            !gated
        });
        if gated {
            continue;
        }
        let mut intersections = Vec::new();
        marker_index.visit(s.rect, |i| {
            intersections.extend(s.rect.intersection(marked[i as usize]));
            true
        });
        for body in union_rects(&intersections) {
            let in_nwell = layout.wells.nwell_at(body);
            let p = indexed_overlap(&p_index, &layout.p_implant_rects, body);
            let n = indexed_overlap(&n_index, &layout.n_implant_rects, body);
            if (in_nwell && p && !n) || (!in_nwell && !p && (n || r.extended.unmarked_n_active)) {
                let region = layout.wells.region(body, in_nwell);
                let high = indexed_overlap(&hv, &layout.hv_marker_rects, body);
                pieces.push((s.id, s.net, region, in_nwell, high, body));
            }
        }
    }
    let index = RectIndex::new(pieces.iter().enumerate().map(|(i, p)| (i as u32, p.5)));
    let mut dsu = Dsu::new(pieces.len());
    for (i, &(_, net, region, p, hv, rect)) in pieces.iter().enumerate() {
        index.visit(rect, |j| {
            let (_, n2, r2, p2, hv2, r) = pieces[j as usize];
            if i < j as usize && (net, region, p, hv) == (n2, r2, p2, hv2) && meets_edge(rect, r) {
                dsu.union(i as u32, j);
            }
            true
        });
    }
    let mut groups = BTreeMap::<u32, Vec<usize>>::new();
    for i in 0..pieces.len() {
        groups.entry(dsu.find(i as u32)).or_default().push(i);
    }
    let name = |id: u32| layout.nets[id as usize].name.clone();
    for group in groups.into_values() {
        let (sid, net, region, p, high, _) = pieces[group[0]];
        let shapes: Vec<_> = group.iter().map(|&i| (net, pieces[i].5)).collect();
        let geometry = shapes
            .iter()
            .map(|&(_, rect)| rect)
            .reduce(Rect::union)
            .unwrap();
        let area: u128 = shapes.iter().map(|x| x.1.area_u128()).sum();
        let perimeter: u128 = exposed_boundary_edges(&shapes)
            .iter()
            .map(|edge| edge.len_dbu() as u128)
            .sum();
        let well = layout.wells.regions[region].net;
        let (anode, cathode) = if p {
            (name(net), name(well))
        } else {
            (name(well), name(net))
        };
        terminal(
            out,
            u8::from(!p),
            &layout.shapes[sid as usize],
            pieces[group[0]].5,
        );
        let model = if high {
            rules.hv_models.as_ref().unwrap_or(&rules.models)
        } else {
            &rules.models
        };
        out.devices.push(SpiceDevice::Diode {
            name: out.diode_count.to_string(),
            anode,
            cathode,
            model: model[usize::from(p)].clone(),
            area_um2: area as f64 / layout.dbu_per_um.powi(2),
            perimeter_um: perimeter as f64 / layout.dbu_per_um,
        });
        out.bounds.push(geometry);
        out.diode_count += 1;
    }
}

struct BipolarGeometry<'a> {
    layout: &'a ConnectedLayout,
    active: RectIndex,
    metal: RectIndex,
    contacts: RectIndex,
    p_implant: RectIndex,
    n_implant: RectIndex,
    gates: RectIndex,
    islands: BTreeMap<u32, Rect>,
}

impl<'a> BipolarGeometry<'a> {
    fn implant(&self, p: bool, body: Rect) -> bool {
        let (index, rects) = if p {
            (&self.p_implant, &self.layout.p_implant_rects)
        } else {
            (&self.n_implant, &self.layout.n_implant_rects)
        };
        indexed_overlap(index, rects, body)
    }

    fn contacts(&self, electrode: Rect) -> Option<&'a ConductorShape> {
        let mut best = None;
        self.contacts.visit(electrode, |i| {
            let cut = self.layout.bipolar_contacts[i as usize];
            if cut.overlaps(electrode)
                && let Some(s) = best_shape(self.layout, &self.metal, cut, |_| true)
                && best.is_none_or(|p: &ConductorShape| s.id < p.id)
            {
                best = Some(s);
            }
            true
        });
        best
    }

    fn contacts_in(&self, electrode: &[Rect]) -> Option<&'a ConductorShape> {
        electrode
            .iter()
            .filter_map(|&rect| self.contacts(rect))
            .min_by_key(|s| s.id)
    }

    fn heterojunction(
        &self,
        rule: &BipolarRule,
        body: Rect,
    ) -> Vec<(
        Rect,
        &'a ConductorShape,
        &'a ConductorShape,
        &'a ConductorShape,
    )> {
        let (Some(e), Some(a), Some(b)) = (rule.emitter, rule.emitter_active, rule.base) else {
            return Vec::new();
        };
        let openings = intersect_rects(&[body], mask(self.layout, e));
        let emitters = intersect_rects(&openings, mask(self.layout, a));
        if emitters.is_empty() {
            return Vec::new();
        }
        let base = subtract_rect_sets(&intersect_rects(&[body], mask(self.layout, b)), &emitters);
        let Some(b) = self.contacts_in(&base) else {
            return Vec::new();
        };
        let collector = best_shape(self.layout, &self.active, body, |s| {
            self.layout.contacted[s.id as usize]
                && !self.implant(true, s.rect)
                && !base.iter().any(|r| r.overlaps(s.rect))
                && !emitters.iter().any(|r| r.overlaps(s.rect))
        });
        let Some(c) = collector else {
            return Vec::new();
        };
        emitters
            .into_iter()
            .filter_map(|e| {
                // Low-voltage emitter windows may land directly on Metal1.
                let s = best_shape(self.layout, &self.metal, e, |_| true)
                    .or_else(|| self.contacts(e))?;
                Some((e, c, b, s))
            })
            .collect()
    }

    fn ring_pnp(
        &self,
        body: Rect,
    ) -> Vec<(
        Rect,
        &'a ConductorShape,
        &'a ConductorShape,
        &'a ConductorShape,
    )> {
        let contains = |outer: Rect, inner: Rect| {
            outer.lx <= inner.lx
                && outer.ly <= inner.ly
                && outer.ux >= inner.ux
                && outer.uy >= inner.uy
        };
        let mut hits = Vec::new();
        self.active.query(body, &mut hits);
        let mut emitters = BTreeMap::new();
        let mut bases = BTreeMap::new();
        for &id in &hits {
            let s = &self.layout.shapes[id as usize];
            if !self.layout.contacted[id as usize]
                || !s.rect.overlaps(body)
                || !self.layout.wells.nwell_at(s.rect)
            {
                continue;
            }
            if self.implant(true, s.rect) {
                if !indexed_overlap(
                    &self.gates,
                    &self.layout.gate_rects,
                    self.islands[&s.island],
                ) {
                    emitters.entry(s.island).or_insert(s);
                }
            } else {
                bases.entry(s.island).or_insert(s);
            }
        }
        let halo = (self.layout.dbu_per_um * 4.0).ceil() as i64;
        let neighbourhood = Rect::new(
            body.lx - halo,
            body.ly - halo,
            body.ux + halo,
            body.uy + halo,
        );
        self.active.query(neighbourhood, &mut hits);
        emitters
            .into_iter()
            .filter_map(|(island, e)| {
                let rect = self.islands[&island];
                let b = bases
                    .iter()
                    .filter(|&(id, _)| contains(self.islands[id], rect))
                    .min_by_key(|&(id, _)| (self.islands[id].area_u128(), *id))
                    .map(|(_, s)| *s)?;
                let c = hits
                    .iter()
                    .map(|&id| &self.layout.shapes[id as usize])
                    .filter(|s| {
                        self.layout.contacted[s.id as usize]
                            && contains(self.islands[&s.island], self.islands[&b.island])
                            && !self.layout.wells.nwell_at(s.rect)
                            && self.implant(true, s.rect)
                    })
                    .min_by_key(|s| (self.islands[&s.island].area_u128(), s.id))?;
                Some((rect, c, b, e))
            })
            .collect()
    }

    fn vertical_bjt(
        &self,
        rule: &BipolarRule,
        body: Rect,
    ) -> Vec<(
        Rect,
        &'a ConductorShape,
        &'a ConductorShape,
        &'a ConductorShape,
    )> {
        let mut hits = Vec::new();
        self.active.query(body, &mut hits);
        let mut e = Vec::new();
        let mut b = Vec::new();
        let mut c = Vec::new();
        for id in hits {
            let s = &self.layout.shapes[id as usize];
            let Some(region) = s.rect.intersection(body) else {
                continue;
            };
            if !self.layout.contacted[id as usize] {
                continue;
            }
            let in_well = self.layout.wells.nwell_at(region);
            let emitter_implant = self.implant(rule.pnp, region);
            let other_implant = self.implant(!rule.pnp, region);
            if emitter_implant && !other_implant && in_well == rule.pnp {
                e.push((region, s));
            } else if other_implant && !emitter_implant && in_well == rule.pnp {
                b.push(s);
            } else if emitter_implant && !other_implant && in_well != rule.pnp {
                c.push(s);
            }
        }
        let (Some(b), Some(c)) = (b.first().copied(), c.first().copied()) else {
            return Vec::new();
        };
        e.into_iter().map(|(rect, e)| (rect, c, b, e)).collect()
    }
}

pub(super) fn emit_bipolar(
    out: &mut ExtractedDevices,
    layout: &ConnectedLayout,
    stack: &ProcessStack,
) {
    let rules = &stack.devices;
    let active_layers: BTreeSet<_> = [rules.diff_layer, rules.tap_layer]
        .into_iter()
        .flatten()
        .collect();
    if !rules
        .extended
        .bipolar
        .iter()
        .any(|r| !mask(layout, r.marker).is_empty())
    {
        return;
    }
    let Some(metal) = stack
        .conductors
        .iter()
        .position(|c| c.kind == ConductorKind::Metal)
    else {
        return;
    };
    let mut islands: BTreeMap<u32, Rect> = BTreeMap::new();
    if rules
        .extended
        .bipolar
        .iter()
        .any(|r| r.ring_collector && !mask(layout, r.marker).is_empty())
    {
        for s in active_layers.iter().flat_map(|&li| layer(layout, li)) {
            islands
                .entry(s.island)
                .and_modify(|r| *r = r.union(s.rect))
                .or_insert(s.rect);
        }
    }
    let geo = BipolarGeometry {
        layout,
        active: RectIndex::new(
            active_layers
                .into_iter()
                .flat_map(|li| layer(layout, li).map(|s| (s.id, s.rect))),
        ),
        metal: shape_index(layout, metal),
        contacts: index_rects(&layout.bipolar_contacts),
        p_implant: index_rects(&layout.p_implant_rects),
        n_implant: index_rects(&layout.n_implant_rects),
        gates: index_rects(&layout.gate_rects),
        islands,
    };
    let name = |s: &ConductorShape| layout.nets[s.net as usize].name.clone();
    let mut seen = BTreeSet::new();
    for rule in &rules.extended.bipolar {
        for &body in mask(layout, rule.marker) {
            let emitters = if rule.emitter.is_some() {
                geo.heterojunction(rule, body)
            } else if rule.ring_collector {
                geo.ring_pnp(body)
            } else {
                geo.vertical_bjt(rule, body)
            };
            let mut grouped = BTreeMap::<_, Vec<_>>::new();
            for (r, c, b, e) in emitters {
                if seen.insert((r, c.net, b.net, e.net)) {
                    grouped
                        .entry((c.net, b.net, e.net))
                        .or_default()
                        .push((r, c, b, e));
                }
            }
            for fingers in grouped.into_values() {
                let (r, c, b, e) = fingers[0];
                let area: u128 = fingers.iter().map(|f| f.0.area_u128()).sum();
                for (i, s) in [c, b, e].into_iter().enumerate() {
                    terminal(out, i as u8, s, s.rect);
                }
                out.devices.push(SpiceDevice::Bipolar {
                    name: out.bipolar_count.to_string(),
                    collector: name(c),
                    base: name(b),
                    emitter: name(e),
                    substrate: rule.substrate_terminal.then(|| {
                        layout.nets[layout.wells.regions[0].net as usize]
                            .name
                            .clone()
                    }),
                    model: rule.model.clone(),
                    emitter_area_um2: area as f64 / layout.dbu_per_um.powi(2),
                    emitter_width_um: r.width().min(r.height()) as f64 / layout.dbu_per_um,
                    emitter_length_um: r.width().max(r.height()) as f64 / layout.dbu_per_um,
                    emitter_count: fingers.len() as u32,
                });
                out.bounds
                    .push(fingers.iter().skip(1).fold(r, |acc, f| acc.union(f.0)));
                out.bipolar_count += 1;
            }
        }
    }
}
