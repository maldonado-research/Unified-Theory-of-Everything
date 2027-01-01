#!/usr/bin/env python3
"""Verify the public payload and run checks on a disposable copy."""
from pathlib import Path, PurePosixPath
import argparse, hashlib, json, platform, shutil, subprocess, sys, tempfile
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parent
UV_CHECKPOINT = Path('checkpoint_2026_11_19/uv_completion')
STABILITY_CHECKPOINT = Path('checkpoint_2026_11_19/radiative_stability')
CONTINUUM_CHECKPOINT = Path('checkpoint_2026_11_19/yukawa_continuum')
TWO_PARTICLE_CHECKPOINT = Path('checkpoint_2026_11_20/two_particle_cut')
COUPLED_CHECKPOINT = Path('checkpoint_2027_01_01/coupled')
FRONT_CHECKPOINT = Path('checkpoint_2027_01_01/front')
PHASE_CHECKPOINT = Path('checkpoint_2026_12_30/phase')
ORBIT_CHECKPOINT = Path('checkpoint_2026_12_30/solid')
TIDAL_CHECKPOINT = Path('checkpoint_2026_12_28/response')
QUIET_CHECKPOINT = Path('checkpoint_2026_12_27/quiet')
SCALAR_MATTER_CHECKPOINT = Path('checkpoint_2026_12_19/compression')
MEDIUM_CHECKPOINT = Path('checkpoint_2026_12_18/medium')
BUDGET_CHECKPOINT = Path('checkpoint_2026_12_18/budget')
SYNC_CHECKPOINT = Path('checkpoint_2026_12_18/synchronization')
EMITTER_CHECKPOINT = Path('checkpoint_2026_12_18/emitter')
INCIDENT_CHECKPOINT = Path('checkpoint_2026_12_15/incident')
CAUSAL_CHECKPOINT = Path('checkpoint_2026_12_15/causal')
REACH_CHECKPOINT = Path('checkpoint_2026_12_15/reach')
MEMORY_CHECKPOINT = Path('checkpoint_2026_12_15/memory')
PULSE_CHECKPOINT = Path('checkpoint_2026_12_15/pulse')
RETURN_CHECKPOINT = Path('checkpoint_2026_12_15/return_wave')
SCALAR_CHECKPOINT = Path('checkpoint_2026_12_15/scalar')
NET_CHECKPOINT = Path('checkpoint_2026_12_14/net')
TENSOR_CHECKPOINT = Path('checkpoint_2026_12_14/tensor')
BATH_CHECKPOINT = Path('checkpoint_2026_12_13/bath')
RESPONSE_CHECKPOINT = Path('checkpoint_2026_12_13/response')
AUTONOMOUS_CHECKPOINT = Path('checkpoint_2026_12_12/autonomous')
COHERENT_CHECKPOINT = Path('checkpoint_2026_12_12/coherent')
DRIVE_CHECKPOINT = Path('checkpoint_2026_12_12/drive')
COMPRESSION_CHECKPOINT = Path('checkpoint_2026_12_12/compression')
MATERIAL_CHECKPOINT = Path('checkpoint_2026_12_12/material')
ECHO_CHECKPOINT = Path('checkpoint_2026_12_12/first_echo')
WAVE_CHECKPOINT = Path('checkpoint_2026_12_12/wave_capture')
WALL_CHECKPOINT = Path('checkpoint_2026_11_20/wall_fermions')
REPLAY_RECEIPTS = {
    UV_CHECKPOINT/'check_matching.py': 'MATCHING.json',
    UV_CHECKPOINT/'check_cut.py': 'CUT.json',
    UV_CHECKPOINT/'check_bounds.py': 'BOUNDS.json',
    UV_CHECKPOINT/'check_box_direct.py': 'BOX_DIRECT.json',
    STABILITY_CHECKPOINT/'check_running.py': 'RUNNING.json',
    STABILITY_CHECKPOINT/'check_quartic.py': 'QUARTIC.json',
    STABILITY_CHECKPOINT/'check_audit.py': 'AUDIT.json',
    STABILITY_CHECKPOINT/'check_detuning.py': 'DETUNING.json',
    STABILITY_CHECKPOINT/'check_rescattering.py': 'RESCATTERING.json',
    STABILITY_CHECKPOINT/'check_closure.py': 'CLOSURE.json',
    CONTINUUM_CHECKPOINT/'check_spectrum.py': 'SPECTRUM.json',
    CONTINUUM_CHECKPOINT/'check_threebody.py': 'THREE_BODY.json',
    CONTINUUM_CHECKPOINT/'check_threshold.py': 'THRESHOLD_BOUND.json',
    CONTINUUM_CHECKPOINT/'check_full_threebody.py': 'FULL_THREE_BODY.json',
    CONTINUUM_CHECKPOINT/'check_rg.py': 'RG_LOG.json',
    CONTINUUM_CHECKPOINT/'check_continuum.py': 'CONTINUUM.json',
    CONTINUUM_CHECKPOINT/'check_projection.py': 'PROJECTION.json',
    TWO_PARTICLE_CHECKPOINT/'check_sterile.py': 'STERILE.json',
    TWO_PARTICLE_CHECKPOINT/'check_vertex.py': 'VERTEX.json',
    TWO_PARTICLE_CHECKPOINT/'check_external.py': 'EXTERNAL.json',
    TWO_PARTICLE_CHECKPOINT/'check_independent.py': 'INDEPENDENT.json',
    TWO_PARTICLE_CHECKPOINT/'check_absorptive.py': 'ABSORPTIVE.json',
    TWO_PARTICLE_CHECKPOINT/'check_cusp.py': 'CUSP.json',
    TWO_PARTICLE_CHECKPOINT/'check_pole_threshold.py': 'POLE_THRESHOLD.json',
    WALL_CHECKPOINT/'check_calibration.py': 'CALIBRATION.json',
    WALL_CHECKPOINT/'check_modes.py': 'MODES.json',
    WALL_CHECKPOINT/'check_band.py': 'BAND.json',
    WALL_CHECKPOINT/'check_tail.py': 'TAIL.json',
    WALL_CHECKPOINT/'check_carriers.py': 'CARRIERS.json',
    WALL_CHECKPOINT/'check_bridge.py': 'BRIDGE.json',
}


def check_replayed_receipt(generated, published):
    """Compare the complete JSON records, allowing different whitespace or key order."""
    def canonical_json(path):
        return json.dumps(json.loads(path.read_text()), sort_keys=True, allow_nan=False)

    if canonical_json(generated) != canonical_json(published):
        raise RuntimeError(f'Replay differs from published {published.name}')


def verify_manifest():
    manifest=json.loads((ROOT/'PUBLIC_MANIFEST.json').read_text())
    seen=set()
    for row in manifest['files']:
        rel=row['path'];path=PurePosixPath(rel)
        if path.is_absolute() or '..' in path.parts or rel in seen:
            raise RuntimeError('Unsafe or repeated manifest path: '+rel)
        seen.add(rel);target=ROOT/rel
        if target.is_symlink() or not target.is_file():
            raise RuntimeError('Missing or nonregular payload: '+rel)
        data=target.read_bytes()
        if len(data)!=row['bytes'] or hashlib.sha256(data).hexdigest()!=row['sha256']:
            raise RuntimeError('Payload hash mismatch: '+rel)
    actual={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*')
            if p.is_file() and '.git' not in p.relative_to(ROOT).parts
            and '.venv' not in p.relative_to(ROOT).parts
            and '__pycache__' not in p.relative_to(ROOT).parts
            and p.name not in {'.DS_Store'}
            and p.relative_to(ROOT).as_posix() not in manifest['excluded_self_and_receipts']}
    if actual!=seen:
        raise RuntimeError('Unexpected/missing payload: '+str(sorted(actual.symmetric_difference(seen))))
    return len(seen)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='Include the numerical pulse benchmark and separate Radau comparison')
    parser.add_argument('--output',type=Path,help='Optional replay receipt destination; must be outside the repository')
    args=parser.parse_args()
    if sys.flags.optimize:
        raise SystemExit('Run verify.py without -O; checkpoint review assertions must remain active.')
    if args.output and (args.output.resolve()==ROOT or ROOT in args.output.resolve().parents):
        raise SystemExit('The replay receipt destination must be outside the repository.')
    count=verify_manifest();print(f'Public payload: PASS ({count} files)',flush=True)
    results=[]
    with tempfile.TemporaryDirectory(prefix='toe-public-replay-') as d:
        work=Path(d)
        shutil.copytree(ROOT/'baseline',work/'baseline')
        shutil.copytree(ROOT/'checkpoint_2026_09_06',work/'checkpoint_2026_09_06')
        shutil.copytree(ROOT/'checkpoint_2026_10_01',work/'checkpoint_2026_10_01')
        shutil.copytree(ROOT/'checkpoint_2026_10_15',work/'checkpoint_2026_10_15')
        shutil.copytree(ROOT/'checkpoint_2026_10_16',work/'checkpoint_2026_10_16')
        shutil.copytree(ROOT/'checkpoint_2026_10_23',work/'checkpoint_2026_10_23')
        shutil.copytree(ROOT/'checkpoint_2026_10_26',work/'checkpoint_2026_10_26')
        shutil.copytree(ROOT/'checkpoint_2026_10_30',work/'checkpoint_2026_10_30')
        shutil.copytree(ROOT/'checkpoint_2026_11_04',work/'checkpoint_2026_11_04')
        shutil.copytree(ROOT/'checkpoint_2026_11_19',work/'checkpoint_2026_11_19')
        shutil.copytree(ROOT/COUPLED_CHECKPOINT,work/COUPLED_CHECKPOINT)
        shutil.copytree(ROOT/FRONT_CHECKPOINT,work/FRONT_CHECKPOINT)
        shutil.copytree(ROOT/PHASE_CHECKPOINT,work/PHASE_CHECKPOINT)
        shutil.copytree(ROOT/ORBIT_CHECKPOINT,work/ORBIT_CHECKPOINT)
        shutil.copytree(ROOT/TIDAL_CHECKPOINT,work/TIDAL_CHECKPOINT)
        shutil.copytree(ROOT/QUIET_CHECKPOINT,work/QUIET_CHECKPOINT)
        shutil.copytree(ROOT/SCALAR_MATTER_CHECKPOINT,work/SCALAR_MATTER_CHECKPOINT)
        shutil.copytree(ROOT/MEDIUM_CHECKPOINT,work/MEDIUM_CHECKPOINT)
        shutil.copytree(ROOT/BUDGET_CHECKPOINT,work/BUDGET_CHECKPOINT)
        shutil.copytree(ROOT/SYNC_CHECKPOINT,work/SYNC_CHECKPOINT)
        shutil.copytree(ROOT/EMITTER_CHECKPOINT,work/EMITTER_CHECKPOINT)
        shutil.copytree(ROOT/INCIDENT_CHECKPOINT,work/INCIDENT_CHECKPOINT)
        shutil.copytree(ROOT/CAUSAL_CHECKPOINT,work/CAUSAL_CHECKPOINT)
        shutil.copytree(ROOT/REACH_CHECKPOINT,work/REACH_CHECKPOINT)
        shutil.copytree(ROOT/MEMORY_CHECKPOINT,work/MEMORY_CHECKPOINT)
        shutil.copytree(ROOT/PULSE_CHECKPOINT,work/PULSE_CHECKPOINT)
        shutil.copytree(ROOT/RETURN_CHECKPOINT,work/RETURN_CHECKPOINT)
        shutil.copytree(ROOT/SCALAR_CHECKPOINT,work/SCALAR_CHECKPOINT)
        shutil.copytree(ROOT/NET_CHECKPOINT,work/NET_CHECKPOINT)
        shutil.copytree(ROOT/TENSOR_CHECKPOINT,work/TENSOR_CHECKPOINT)
        shutil.copytree(ROOT/BATH_CHECKPOINT,work/BATH_CHECKPOINT)
        shutil.copytree(ROOT/RESPONSE_CHECKPOINT,work/RESPONSE_CHECKPOINT)
        shutil.copytree(ROOT/AUTONOMOUS_CHECKPOINT,work/AUTONOMOUS_CHECKPOINT)
        shutil.copytree(ROOT/COHERENT_CHECKPOINT,work/COHERENT_CHECKPOINT)
        shutil.copytree(ROOT/DRIVE_CHECKPOINT,work/DRIVE_CHECKPOINT)
        shutil.copytree(ROOT/COMPRESSION_CHECKPOINT,work/COMPRESSION_CHECKPOINT)
        shutil.copytree(ROOT/MATERIAL_CHECKPOINT,work/MATERIAL_CHECKPOINT)
        shutil.copytree(ROOT/ECHO_CHECKPOINT,work/ECHO_CHECKPOINT)
        shutil.copytree(ROOT/WAVE_CHECKPOINT,work/WAVE_CHECKPOINT)
        shutil.copytree(ROOT/'checkpoint_2026_11_20',work/'checkpoint_2026_11_20')
        baseline=Path('baseline/TOE_N00AK_r1_PUBLIC')
        code=baseline/'code'
        cp=Path('checkpoint_2026_09_06')
        stages=[
            ('baseline input manifest',baseline/'verify_manifest.py',[]),
            ('baseline tree and conditional algebra',code/'verify_public.py',['--output','results/replay_normal.json']),
            ('baseline optimized semantic comparison',code/'verify_public.py',['--output','results/replay_optimized.json','--compare','results/replay_normal.json']),
            ('routed seed exact rational controls',cp/'routed_loop/verify_routed_pole.py',[]),
            ('separate tensor routing',cp/'routed_loop_independent.py',[]),
            ('exact weak-pulse lower bound',cp/'dynamic_eft_exact_bound.py',[]),
            ('scalar continuum controls',cp/'continuum_bridge/verify_continuum_bridge.py',[]),
            ('local Green representative and gauge ambiguity',Path('checkpoint_2026_10_01/verify_green_representative.py'),[]),
            ('sourced sterile contacts and Schur invariance',Path('checkpoint_2026_10_01/verify_sourced_sterile_identity.py'),[]),
            ('one-hypercharge-leg seed and transverse residue',Path('checkpoint_2026_10_15/verify_gauge_leg.py'),[]),
            ('independent gauge-leg angular reduction',Path('checkpoint_2026_10_15/verify_gauge_asymptotic.py'),[]),
            ('literal action and charge-conjugated gauge sign',Path('checkpoint_2026_10_15/operator_map/verify_action_sign.py'),[]),
            ('local transverse operators and sourced contacts',Path('checkpoint_2026_10_15/operator_map/verify_operator_map.py'),[]),
            ('exact transverse Ward-kernel classification',Path('checkpoint_2026_10_15/operator_map/verify_transverse_space.py'),[]),
            ('seven two-hypercharge-leg simplex residues',Path('checkpoint_2026_10_15/two_gauge_leg/verify_two_b.py'),[]),
            ('independent two-hypercharge-leg angular residues',Path('checkpoint_2026_10_15/two_gauge_leg/verify_two_b_angular.py'),[]),
            ('unintegrated two-hypercharge-leg vertices and Ward identity',Path('checkpoint_2026_10_15/two_gauge_leg/verify_two_b_vertices.py'),[]),
            ('one-weak-field index contractions and triangle residues',Path('checkpoint_2026_10_15/electroweak_source/verify_one_w.py'),[]),
            ('independent weak-field angular coefficients and photon projection',Path('checkpoint_2026_10_15/electroweak_source/verify_su2_independent.py'),[]),
            ('combined hypercharge source packet and equation residuals',Path('checkpoint_2026_10_15/electroweak_source/verify_selected_packet.py'),[]),
            ('indexed field redefinitions and integrated residual adjoints',Path('checkpoint_2026_10_15/field_redefinition/verify_field_redefinition.py'),[]),
            ('independent Grassmann and action-variation audit',Path('checkpoint_2026_10_15/field_redefinition/independent_action_audit.py'),[]),
            ('neutral quadratic projection and canonical pole/source transport',Path('checkpoint_2026_10_15/field_redefinition/verify_canonical.py'),[]),
            ('dimension-six normalization acting on a dimension-five source',Path('checkpoint_2026_10_15/field_redefinition/verify_lower_order_closure.py'),[]),
            ('independent component Grassmann lower-order closure',Path('checkpoint_2026_10_15/field_redefinition/independent_grassmann_closure_check.py'),[]),
            ('ordered two-weak and mixed-gauge simplex residues',Path('checkpoint_2026_10_15/nonabelian_gauge/verify_two_weak.py'),['--json']),
            ('independent non-Abelian two-gauge angular residues',Path('checkpoint_2026_10_15/nonabelian_gauge/verify_two_gauge_angular.py'),[]),
            ('matrix curvature and two/three-gauge functional Ward identities',Path('checkpoint_2026_10_15/nonabelian_gauge/verify_covariant_action.py'),[]),
            ('thirty-three three-gauge loop residues and neutral charged projection',Path('checkpoint_2026_10_15/nonabelian_gauge/verify_three_gauge.py'),[]),
            ('independent three-gauge exact cubature integration',Path('checkpoint_2026_10_15/nonabelian_gauge/verify_three_gauge_cubature.py'),[]),
            ('individual three-gauge diagram cross-route comparison',Path('checkpoint_2026_10_15/nonabelian_gauge/compare_three_gauge_routes.py'),[]),
            ('matrix electroweak source reduction and indexed field changes',Path('checkpoint_2026_10_15/interacting_reduction/verify_electroweak_reduction.py'),[]),
            ('independent non-Abelian action and combined weak-flavor audit',Path('checkpoint_2026_10_15/interacting_reduction/independent_ew_audit.py'),[]),
            ('ordered weak-current descendants and gauge-coordinate projections',Path('checkpoint_2026_10_15/interacting_reduction/verify_current_projection.py'),[]),
            ('interacting differential normalization and mass-source transport',Path('checkpoint_2026_10_15/interacting_reduction/verify_interacting_canonical.py'),[]),
            ('active and retained-mass strength algebraic bases',Path('checkpoint_2026_10_15/operator_basis/verify_active_tensor_basis.py'),[]),
            ('independent active tensor invariant and Grassmann quotient',Path('checkpoint_2026_10_15/operator_basis/independent_tensor_basis.py'),[]),
            ('spectator-current algebraic bases and identical-lepton Fierz transport',Path('checkpoint_2026_10_15/operator_basis/verify_current_operator_basis.py'),[]),
            ('independent current coefficient reconstruction and rank witnesses',Path('checkpoint_2026_10_15/operator_basis/independent_current_basis.py'),[]),
            ('symmetric-seed source image and relative flavor bound',Path('checkpoint_2026_10_15/operator_basis/verify_seed_flavor_image.py'),[]),
            ('selected all-field bridge and off-shell scalar Hessian',Path('checkpoint_2026_10_16/action_completion/verify_field_map_composition.py'),[]),
            ('independent neutral Grassmann action-map composition',Path('checkpoint_2026_10_16/action_completion/independent_composition_audit.py'),[]),
            ('scalar gauge-current reduction with interaction sources',Path('checkpoint_2026_10_16/action_completion/verify_scalar_current_reduction.py'),[]),
            ('independent scalar invariant and sourced-divergence audit',Path('checkpoint_2026_10_16/action_completion/independent_scalar_audit.py'),[]),
            ('charged-lepton and quark spectator Yukawa transport',Path('checkpoint_2026_10_16/action_completion/verify_spectator_yukawa.py'),[]),
            ('curvature scalar-derivative basis and row-source transport',Path('checkpoint_2026_10_16/derivative_projection/verify_curvature_derivative.py'),[]),
            ('independent curvature invariant and source audit',Path('checkpoint_2026_10_16/derivative_projection/independent_curvature_audit.py'),[]),
            ('complete neutrino-source active field-content projection',Path('checkpoint_2026_10_16/derivative_projection/verify_active_source_projection.py'),[]),
            ('independent active projection and sourced noncommutation audit',Path('checkpoint_2026_10_16/derivative_projection/independent_active_audit.py'),[]),
            ('complex Majorana mass recurrences and source covariance',Path('checkpoint_2026_10_16/derivative_projection/verify_complex_mass_covariance.py'),[]),
            ('pure Yukawa two-point Feynman-parameter UV poles',Path('checkpoint_2026_10_16/yukawa_counterterms/verify_yukawa_two_point.py'),[]),
            ('independent Yukawa two-point asymptotic radial integration',Path('checkpoint_2026_10_16/yukawa_counterterms/independent_two_point_audit.py'),[]),
            ('proper Yukawa vertex topology and restricted parameter running',Path('checkpoint_2026_10_16/yukawa_counterterms/verify_yukawa_vertex.py'),[]),
            ('independent proper Yukawa vertex and Majorana UV audit',Path('checkpoint_2026_10_16/yukawa_counterterms/independent_vertex_audit.py'),[]),
            ('seed external-field pole and canonical-epsilon RG contribution',Path('checkpoint_2026_10_16/yukawa_counterterms/verify_seed_field_transport.py'),[]),
            ('derivative-seed Yukawa proper topology and derivative placements',Path('checkpoint_2026_10_23/seed_yukawa/verify_seed_topology.py'),[]),
            ('seed four-lepton Feynman-parameter pole and literal action',Path('checkpoint_2026_10_23/seed_yukawa/verify_four_lepton.py'),[]),
            ('independent seed four-lepton auxiliary-mass and Gaussian audit',Path('checkpoint_2026_10_23/seed_yukawa/independent_four_lepton.py'),[]),
            ('seed four-Higgs Feynman-parameter polynomial and action',Path('checkpoint_2026_10_23/seed_yukawa/verify_four_scalar.py'),[]),
            ('independent seed four-Higgs angular integration and Wick audit',Path('checkpoint_2026_10_23/seed_yukawa/independent_four_scalar.py'),[]),
            ('primitive Green mixing flavor image and retained phase sources',Path('checkpoint_2026_10_23/seed_yukawa/verify_green_mixing.py'),[]),
            ('mixed seed Yukawa Feynman-parameter pole',Path('checkpoint_2026_10_26/mixed_yukawa/verify_mixed_seed_pole.py'),[]),
            ('independent mixed seed angular and action audit',Path('checkpoint_2026_10_26/mixed_yukawa/independent_mixed_audit.py'),[]),
            ('mixed sourced action identity and conjugate-safe field change',Path('checkpoint_2026_10_26/mixed_yukawa/verify_mixed_source_identity.py'),[]),
            ('combined matter phase and source transport',Path('checkpoint_2026_10_26/combined_matter/verify_combined_phase.py'),[]),
            ('independent combined matter phase audit',Path('checkpoint_2026_10_26/combined_matter/independent_combined_audit.py'),[]),
            ('Yukawa phase source obstruction and flavor covariance',Path('checkpoint_2026_10_26/combined_matter/verify_yukawa_phase_obstruction.py'),[]),
            ('selected real matter normalization and retained sources',Path('checkpoint_2026_10_30/real_matter/verify_real_matter.py'),[]),
            ('independent real matter normalization audit',Path('checkpoint_2026_10_30/real_matter/independent_real_audit.py'),[]),
            ('scalar field-space curvature before and after normalization',Path('checkpoint_2026_10_30/real_matter/verify_scalar_geometry.py'),[]),
            ('common cancelling action and selected neutral transport',Path('checkpoint_2026_11_04/common_action/verify_common_action.py'),[]),
            ('independent common action and tree-seed transport audit',Path('checkpoint_2026_11_04/common_action/independent_common_audit.py'),[]),
            ('common action canonical dimension and spurion grading',Path('checkpoint_2026_11_04/common_action/verify_sector_grading.py'),[]),
            ('finite four-lepton triangle momentum subtraction',Path('checkpoint_2026_11_19/four_lepton/verify_finite_triangle.py'),[]),
            ('independent four-lepton angular integration',Path('checkpoint_2026_11_19/four_lepton/independent_finite.py'),[]),
            ('four-lepton Fierz convention and finite local shift',Path('checkpoint_2026_11_19/four_lepton/verify_fierz_scheme.py'),[]),
            ('four-lepton cancellation resolved by sterile mass',Path('checkpoint_2026_11_19/four_lepton/verify_mass_resolution.py'),[]),
            ('on-shell four-lepton triangle and its two-scalar discontinuity',Path('checkpoint_2026_11_19/on_shell/verify_on_shell.py'),[]),
            ('independent two-scalar phase-space cut',Path('checkpoint_2026_11_19/on_shell/independent_cut.py'),[]),
            ('sterile-mass identifiability in the shared-threshold cut',Path('checkpoint_2026_11_19/on_shell/verify_mass_identifiability.py'),[]),
            ('lower bound on the mean of forward and inverse transition rates',Path('checkpoint_2026_11_19/on_shell/verify_inverse_rate.py'),[]),
            ('dimension-five and derivative interactions in the on-shell triangle',Path('checkpoint_2026_11_19/energy_scan/verify_lower_operator.py'),[]),
            ('reciprocal rate bounds across energies with a shared dimension-five coefficient',Path('checkpoint_2026_11_19/energy_scan/verify_rate_scan.py'),[]),
            ('on-shell contact projection at dimension five and seven',Path('checkpoint_2026_11_19/energy_scan/verify_contact_projection.py'),[]),
            ('one-direction energy scan with complex local coefficients',Path('checkpoint_2026_11_19/energy_scan/verify_single_direction.py'),[]),
            ('finite-energy certificate for the projected scan',Path('checkpoint_2026_11_19/energy_scan/verify_scan_certificate.py'),[]),
            ('two-pair Majorana tree matching and heavy-mass expansion', UV_CHECKPOINT/'check_matching.py', []),
            ('two-scalar unitarity cut with both Majorana pairs resolved', UV_CHECKPOINT/'check_cut.py', []),
            ('finite one-loop box by dispersion and heavy-mass truncation bounds', UV_CHECKPOINT/'check_bounds.py', []),
            ('independent direct evaluation of the finite Majorana box and its rate', UV_CHECKPOINT/'check_box_direct.py', []),
            ('one-loop Yukawa evolution of the tuned mass moments', STABILITY_CHECKPOINT/'check_running.py', []),
            ('scalar quartic correction at zero external momentum', STABILITY_CHECKPOINT/'check_quartic.py', []),
            ('one-loop electron-flavor dimension-five matching audit', STABILITY_CHECKPOINT/'check_audit.py', []),
            ('sensitivity of the four-lepton rate to the electron Yukawa ratio', STABILITY_CHECKPOINT/'check_detuning.py', []),
            ('scalar quartic rescattering in the four-lepton amplitude', STABILITY_CHECKPOINT/'check_rescattering.py', []),
            ('three reciprocal mean rates and a directional difference at finite detuning', STABILITY_CHECKPOINT/'check_closure.py', []),
            ('pole-normalized scalar spectrum from a lepton and a Majorana singlet', CONTINUUM_CHECKPOINT/'check_spectrum.py', []),
            ('three-particle cut of the scalar propagator insertion', CONTINUUM_CHECKPOINT/'check_threebody.py', []),
            ('bound on other tree contributions at the three-body threshold', CONTINUUM_CHECKPOINT/'check_threshold.py', []),
            ('full three-particle unitarity contribution below the next singlet threshold', CONTINUUM_CHECKPOINT/'check_full_threebody.py', []),
            ('renormalization-scale logarithm of the pure-Yukawa four-lepton amplitude', CONTINUUM_CHECKPOINT/'check_rg.py', []),
            ('finite scalar propagator insertion in the two-loop four-lepton rate', CONTINUUM_CHECKPOINT/'check_continuum.py', []),
            ('Yukawa contributions to the four-rate consistency test', CONTINUUM_CHECKPOINT/'check_projection.py', []),
            ('sterile propagator insertion in the two-scalar cut', TWO_PARTICLE_CHECKPOINT/'check_sterile.py', []),
            ('finite vertex correction in the two-scalar cut', TWO_PARTICLE_CHECKPOINT/'check_vertex.py', []),
            ('external residues and running in the two-scalar cut', TWO_PARTICLE_CHECKPOINT/'check_external.py', []),
            ('independent calculation of the finite production vertex', TWO_PARTICLE_CHECKPOINT/'check_independent.py', []),
            ('two-particle and three-particle contributions to four-lepton absorption', TWO_PARTICLE_CHECKPOINT/'check_absorptive.py', []),
            ('one-sided real-amplitude threshold cusp from unitarity and analyticity', TWO_PARTICLE_CHECKPOINT/'check_cusp.py', []),
            ('sterile pole shift and threshold splitting at fixed running masses', TWO_PARTICLE_CHECKPOINT/'check_pole_threshold.py', []),
            ('closed-sphere fermion normalization and independent calibration', WALL_CHECKPOINT/'check_calibration.py', []),
            ('neutral Majorana modes on a closed-wall trace', WALL_CHECKPOINT/'check_modes.py', []),
            ('high-shell occupations of two neutral fermion masses', WALL_CHECKPOINT/'check_band.py', []),
            ('high-frequency bounds for closed-wall fermions', WALL_CHECKPOINT/'check_tail.py', []),
            ('charged-matter yield from a prepared singlet population', WALL_CHECKPOINT/'check_carriers.py', []),
            ('closed-wall geometry and matter-budget comparison', WALL_CHECKPOINT/'check_bridge.py', []),
            ('reciprocity, the two-mode action and dual stress', WAVE_CHECKPOINT/'check_ports.py', []),
            ('radiation reservoir, pressure work and late-time identities', WAVE_CHECKPOINT/'check_wall.py', []),
            ('two radial fluxes, scaled clock and volume bounds', ECHO_CHECKPOINT/'check_identities.py', []),
            ('conserved current, heat endpoint and pressure derivative', MATERIAL_CHECKPOINT/'check_material.py', []),
            ('conditional material density bounds on the earlier clock', MATERIAL_CHECKPOINT/'check_density.py', []),
            ('compression, impulse response and heat kernel', COMPRESSION_CHECKPOINT/'check_front.py', []),
            ('finite-rate stress, stored energy and cone bounds', COMPRESSION_CHECKPOINT/'check_response.py', []),
            ('driven vacuum identities and first-light expansion', DRIVE_CHECKPOINT/'check_vacuum.py', []),
            ('two-mode donor and launch enclosure for all angles', DRIVE_CHECKPOINT/'check_geometry.py', []),
            ('driven energy and contraction bounds', DRIVE_CHECKPOINT/'check_bound.py', []),
            ('bath depletion and recovery time bounds', DRIVE_CHECKPOINT/'check_return.py', []),
            ('optimal passive capture and full-circle coupling bounds', COHERENT_CHECKPOINT/'check_control.py', []),
            ('radiation launch bounds for every donor angle', COHERENT_CHECKPOINT/'check_angles.py', []),
            ('turn threshold, work budget and deadline', COHERENT_CHECKPOINT/'check_gate.py', []),
            ('uniform ordinary and barrier thresholds', COHERENT_CHECKPOINT/'check_uniform.py', []),
            ('earlier bath depletion with radiation losses', COHERENT_CHECKPOINT/'check_retro.py', []),
            ('sign reversal and projection tests', COHERENT_CHECKPOINT/'check_readout.py', []),
            ('finite-time reachability and write cost', COHERENT_CHECKPOINT/'check_gramian.py', []),
            ('two-coordinate capture with clock access', COHERENT_CHECKPOINT/'check_two.py', []),
            ('finite rotation, barrier crossing and first turn', COHERENT_CHECKPOINT/'check_turn.py', []),
            ('accelerated expansion for 18000 model time units', COHERENT_CHECKPOINT/'check_expansion.py', []),
            ('finite maximum and renewed contraction', COHERENT_CHECKPOINT/'check_late.py', []),
            ('growth before and at maximum radius', COHERENT_CHECKPOINT/'check_bounds.py', []),
            ('smooth capture bounds for local input power', AUTONOMOUS_CHECKPOINT/'check_write.py', []),
            ('density trigger and scalar climb with bath exchange', AUTONOMOUS_CHECKPOINT/'check_trigger.py', []),
            ('autonomous first turn and recollapse estimates', AUTONOMOUS_CHECKPOINT/'check_return.py', []),
            ('pressure and entropy of the scaled and unscaled responses', AUTONOMOUS_CHECKPOINT/'check_thermo.py', []),
            ('positive density propagation and first light constraints', AUTONOMOUS_CHECKPOINT/'check_spatial.py', []),
            ('gauge triplet on a round three-sphere', AUTONOMOUS_CHECKPOINT/'check_gauge.py', []),
            ('force budget on the published HDblast turning histories', RESPONSE_CHECKPOINT/'check_work.py', []),
            ('pressure integral and waiting limits', RESPONSE_CHECKPOINT/'check_pressure.py', []),
            ('measurement lag and delayed climb bounds', RESPONSE_CHECKPOINT/'check_sensor.py', []),
            ('finite response energy and sound speed', RESPONSE_CHECKPOINT/'check_thermo.py', []),
            ('normalized relaxation through the first turn', RESPONSE_CHECKPOINT/'check_fast.py', []),
            ('thermal work and rotation variance', RESPONSE_CHECKPOINT/'check_noise.py', []),
            ('current action, pressure and work', BATH_CHECKPOINT/'check_action.py', []),
            ('finite spectrum and uniform first minimum', BATH_CHECKPOINT/'check_turn.py', []),
            ('quantum work moments for prescribed motion', BATH_CHECKPOINT/'check_quantum.py', []),
            ('HDblast impulse and two-pulse discrimination', BATH_CHECKPOINT/'check_echo.py', []),
            ('common events in two reservoir grids', BATH_CHECKPOINT/'check_match.py', []),
            ('conformal field and material speed test', BATH_CHECKPOINT/'check_field.py', []),
            ('continued expansion through the first oscillator echo', TENSOR_CHECKPOINT/'check_return.py', []),
            ('positive gross return of comoving work', TENSOR_CHECKPOINT/'check_work.py', []),
            ('tensor Einstein equation and junction conditions', TENSOR_CHECKPOINT/'check_junction.py', []),
            ('moving boundary energy and rapidity', TENSOR_CHECKPOINT/'check_energy.py', []),
            ('two-shell transmission and trace inequalities', TENSOR_CHECKPOINT/'check_dust.py', []),
            ('narrow-packet transmission and amplification', TENSOR_CHECKPOINT/'check_diagnostic.py', []),
            ('three-site quadrupole reconstruction', TENSOR_CHECKPOINT/'check_angular.py', []),
            ('mixtures of shifted oscillator spectra and independent frequency errors', NET_CHECKPOINT/'check_spectrum.py', []),
            ('net comoving work from a backward momentum estimate', NET_CHECKPOINT/'check_net.py', []),
            ('scalar material perturbations and hidden oscillator response', SCALAR_CHECKPOINT/'check_material.py', []),
            ('scalar junction conditions in two gauges', SCALAR_CHECKPOINT/'check_junction.py', []),
            ('intrinsic curvature, Weyl constraints and material expansion', SCALAR_CHECKPOINT/'check_intrinsic.py', []),
            ('analytic shell extension and volume comparison', SCALAR_CHECKPOINT/'check_bulk.py', []),
            ('angular threshold for local reversal', SCALAR_CHECKPOINT/'check_threshold.py', []),
            ('five-dimensional scalar vacuum reconstruction', SCALAR_CHECKPOINT/'check_vacuum.py', []),
            ('master wave boundary and density constraint propagation', SCALAR_CHECKPOINT/'check_master.py', []),
            ('compensated impulse and intrinsic curvature benchmark', SCALAR_CHECKPOINT/'check_related.py', []),
            ('spherical source, null energy and material flow', PULSE_CHECKPOINT/'check_symmetry.py', []),
            ('activation time and hidden marker perturbation', PULSE_CHECKPOINT/'check_marker.py', []),
            ('angular minimizer and compensated profiles', PULSE_CHECKPOINT/'check_related.py', []),
            ('constraints on pulse histories from quiet oscillator data', PULSE_CHECKPOINT/'check_reach.py', []),
            ('sensitivity to errors in oscillator records', PULSE_CHECKPOINT/'check_condition.py', []),
            ('history derivatives and spatial forcing', PULSE_CHECKPOINT/'check_rate.py', []),
            ('finite mismatch estimate for smooth drives', PULSE_CHECKPOINT/'check_robust.py', []),
            ('causal domain for two moving shells', RETURN_CHECKPOINT/'check_geometry.py', []),
            ('trip count and stretching of the radial return map', RETURN_CHECKPOINT/'check_related.py', []),
            ('deformed scalar bulk energy and endpoint flux', RETURN_CHECKPOINT/'check_energy.py', []),
            ('two-sided pressureless junction and dust conservation', RETURN_CHECKPOINT/'check_donor.py', []),
            ('first two scalar and tensor reflection coefficients', RETURN_CHECKPOINT/'check_symbol.py', []),
            ('local reconstruction of the donor and its conditioning', RETURN_CHECKPOINT/'check_inversion.py', []),
            ('comoving dust front and density', RETURN_CHECKPOINT/'check_dust_response.py', []),
            ('wall return, density equation and front coefficients', RETURN_CHECKPOINT/'check_reception.py', []),
            ('scalar-only inference from five degrees and conditioning', RETURN_CHECKPOINT/'check_five.py', []),
            ('numerical dust step and exact interior test wave', RETURN_CHECKPOINT/'check_solver.py', []),
            ('variation of the local clock and the memory integral', MEMORY_CHECKPOINT/'check_kernel.py', []),
            ('omitted harmonics and fixed history estimates', MEMORY_CHECKPOINT/'check_tail.py', []),
            ('integrated correction and jumps at the shoulder', MEMORY_CHECKPOINT/'check_inertia.py', []),
            ('joint limit of time and bandwidth at activation', MEMORY_CHECKPOINT/'check_crossover.py', []),
            ('equal stresses with opposite local volume changes', MEMORY_CHECKPOINT/'check_nonlinear.py', []),
            ('quiet history restriction on isolated phase rotations', MEMORY_CHECKPOINT/'check_phase.py', []),
            ('two prescribed pulses with equal energy in every mode', MEMORY_CHECKPOINT/'check_translation.py', []),
            ('moment cancellation for a change of composition', MEMORY_CHECKPOINT/'check_composition.py', []),
            ('delayed return after equal energy and zero force', MEMORY_CHECKPOINT/'check_hidden.py', []),
            ('causal convolution against individual rotations', MEMORY_CHECKPOINT/'check_history.py', []),
            ('paired sensitivities and resolution of the dust signal', MEMORY_CHECKPOINT/'check_grid.py', []),
            ('intrinsic matter dynamics and vacuum junction identities', REACH_CHECKPOINT/'check_local.py', []),
            ('signed geometry and the rest-frame pressure condition', REACH_CHECKPOINT/'check_boundary.py', []),
            ('corrected radiation label and prescribed pole rates', REACH_CHECKPOINT/'check_repair.py', []),
            ('restrictions on residual stores from the original loading', REACH_CHECKPOINT/'check_labels.py', []),
            ('field displacement from finite oscillator records', REACH_CHECKPOINT/'check_displacement.py', []),
            ('joint energy requirement for displacement and force', REACH_CHECKPOINT/'check_budget.py', []),
            ('compensated initial moments at scalar release', REACH_CHECKPOINT/'check_moments.py', []),
            ('first angular coefficients for uniform stress data', REACH_CHECKPOINT/'check_marker.py', []),
            ('material clocks and ordering of the volume extrema', REACH_CHECKPOINT/'check_clocks.py', []),
            ('effect of tidal data on the cubic coefficient', REACH_CHECKPOINT/'check_tides.py', []),
            ('minimum mean change under tidal cancellation', REACH_CHECKPOINT/'check_cost.py', []),
            ('unforced scalar variation with fixed total energy density', REACH_CHECKPOINT/'check_field.py', []),
            ('coalescence of local turns near homogeneous data', REACH_CHECKPOINT/'check_near.py', []),
            ('equal-clock wave reconstruction and characteristic identities', CAUSAL_CHECKPOINT/'check_inverse.py', []),
            ('causal orders for vacuum scattering and the dust return', CAUSAL_CHECKPOINT/'check_front.py', []),
            ('trigger saturation and the sign of the rate after saturation', CAUSAL_CHECKPOINT/'check_joins.py', []),
            ('incident regularity and approximation bounds', CAUSAL_CHECKPOINT/'check_smooth.py', []),
            ('mass matching and the homogeneous work bound', CAUSAL_CHECKPOINT/'check_mass.py', []),
            ('energy adjustment preserving three oscillator moments', CAUSAL_CHECKPOINT/'check_fill.py', []),
            ('waiting interval for matching the original cutoff stores', CAUSAL_CHECKPOINT/'check_wait.py', []),
            ('sufficient conditions for a turn along a material trajectory', CAUSAL_CHECKPOINT/'check_pole.py', []),
            ('force and density restrictions at a local turn', CAUSAL_CHECKPOINT/'check_force.py', []),
            ('angular averages, a frequency cutoff and pointwise signs', CAUSAL_CHECKPOINT/'check_resolution.py', []),
            ('tidal gradients and equal algebraic curvature data', CAUSAL_CHECKPOINT/'check_observer.py', []),
            ('causal emission times and radial support', INCIDENT_CHECKPOINT/'check_delay.py', []),
            ('inverse transmission through moving dust', INCIDENT_CHECKPOINT/'check_transmission.py', []),
            ('least initial wave energy and the null endpoint', INCIDENT_CHECKPOINT/'check_minimum.py', []),
            ('rational bounds for the regular interior solution', INCIDENT_CHECKPOINT/'check_static.py', []),
            ('tidal steps and derivative bounds at the receiver', INCIDENT_CHECKPOINT/'check_regularity.py', []),
            ('finite bandwidth in the receiver clock', INCIDENT_CHECKPOINT/'check_bandwidth.py', []),
            ('compact stress, supporting density and dust mass', INCIDENT_CHECKPOINT/'check_source.py', []),
            ('orbit support and twenty particle moments', INCIDENT_CHECKPOINT/'check_kinetic.py', []),
            ('free particle stresses and sharp snapshot counts', EMITTER_CHECKPOINT/'check_ballistic.py', []),
            ('clock action, stress variation and signs', EMITTER_CHECKPOINT/'check_action.py', []),
            ('proper time energy, clamped gap and sharp switch cost', EMITTER_CHECKPOINT/'check_cost.py', []),
            ('complete stress of a switched scalar perturbation', EMITTER_CHECKPOINT/'check_pressure.py', []),
            ('kinetic Hessian and characteristic speeds', EMITTER_CHECKPOINT/'check_principal.py', []),
            ('weighted edge energy and growing tests', EMITTER_CHECKPOINT/'check_boundary.py', []),
            ('synchronization probability and preparation information', EMITTER_CHECKPOINT/'check_related.py', []),
            ('six launch derivatives, sharp switch and ellipse gain', SYNC_CHECKPOINT/'check_actuator.py', []),
            ('radial stress, containment and stationary support', SYNC_CHECKPOINT/'check_radial.py', []),
            ('preparation records and project inventory', SYNC_CHECKPOINT/'check_related.py', []),
            ('tail gradient tradeoff and finite gain', BUDGET_CHECKPOINT/'check_tradeoff.py', []),
            ('vacuum potential and literature records', BUDGET_CHECKPOINT/'check_sources.py', []),
            ('static emitter layers and project inventory', BUDGET_CHECKPOINT/'check_related.py', []),
            ('enclosed mass from optical data and a partial band ambiguity', BUDGET_CHECKPOINT/'check_inverse.py', []),
            ('elastic shear action and scalar edge obstruction', MEDIUM_CHECKPOINT/'check_elastic.py', []),
            ('tensor normalization and collisionless response', MEDIUM_CHECKPOINT/'check_sources.py', []),
            ('thin shell potential and scattering phase', MEDIUM_CHECKPOINT/'check_thin.py', []),
            ('tensor spectrum of the static emitter and project inventory', MEDIUM_CHECKPOINT/'check_related.py', []),
            ('optimal reading times and bounded error for three populations', SCALAR_MATTER_CHECKPOINT/'check_design.py', []),
            ('scalar master references and literature inventory', SCALAR_MATTER_CHECKPOINT/'check_sources.py', []),
            ('conserved silent sources and reciprocity', SCALAR_MATTER_CHECKPOINT/'check_silent.py', []),
            ('static shell ripple asymptotics and project inventory', SCALAR_MATTER_CHECKPOINT/'check_related.py', []),
            ('exact forward ambiguity and return sampling certificate', QUIET_CHECKPOINT/'check_design.py', []),
            ('quiet launch flux bounds and project inventory', QUIET_CHECKPOINT/'check_related.py', []),
            ('transmission against three analytic moments', QUIET_CHECKPOINT/'check_front.py', []),
            ('exact error thresholds for two material laws', TIDAL_CHECKPOINT/'check_design.py', []),
            ('rate variance and the isotropic comparison', TIDAL_CHECKPOINT/'check_context.py', []),
            ('radial tide and independent vacuum transfer', TIDAL_CHECKPOINT/'check_detector.py', []),
            ('layer trajectories with a relaxing pressure', TIDAL_CHECKPOINT/'check_material.py', []),
            ('circular orbit propagator and angular kernel', ORBIT_CHECKPOINT/'check_stability.py', []),
            ('stationary directions and five shear responses', ORBIT_CHECKPOINT/'check_context.py', []),
            ('coupled tensor energy and mass signs', ORBIT_CHECKPOINT/'check_energy.py', []),
            ('two shear probes and the fourth moment', ORBIT_CHECKPOINT/'check_inverse.py', []),
            ('circular streams on the two-sphere', PHASE_CHECKPOINT/'check_circles.py', []),
            ('local tidal readout and constraint calibration', PHASE_CHECKPOINT/'check_axial.py', []),
            ('rational positivity bound for the compact sphere', PHASE_CHECKPOINT/'check_positive.py', []),
            ('cell averages and noise in the fourth moments', PHASE_CHECKPOINT/'check_noise.py', []),
            ('initial stress and the causal tidal integral', FRONT_CHECKPOINT/'check_front.py', []),
            ('geometric preparation and propagation cancellation', FRONT_CHECKPOINT/'check_geometric.py', []),
            ('weighted constraints on the exterior response', FRONT_CHECKPOINT/'check_range.py', []),
            ('characteristic propagation to null infinity', FRONT_CHECKPOINT/'check_vacuum.py', []),
            ('fixed-order gravitational feedback recurrence', COUPLED_CHECKPOINT/'check_feedback.py', []),
            ('pressure weight and feedback extrema', COUPLED_CHECKPOINT/'check_extrema.py', []),
            ('coupled arrival and discretization controls', COUPLED_CHECKPOINT/'check_results.py', []),
            ('six passages through the particle response', COUPLED_CHECKPOINT/'check_orders.py', []),
        ]
        if args.full:
            stages.extend([
                ('great circle transport for axial harmonics', COUPLED_CHECKPOINT/'check_angles.py', []),
                ('optical sphere and two vacuum stations', COUPLED_CHECKPOINT/'check_background.py', []),
                ('characteristic integrals on nonuniform grids', COUPLED_CHECKPOINT/'check_operator.py', []),
                ('particle trajectories and the integrated kernels', COUPLED_CHECKPOINT/'check_stream.py', []),
                ('selected coupled evolutions from source', COUPLED_CHECKPOINT/'check_live.py', []),
                ('joint refinement at four delays', COUPLED_CHECKPOINT/'check_refined.py', []),
                ('vacuum transfer between two finite stations', COUPLED_CHECKPOINT/'check_stations.py', []),
                ('velocity sampling and coupled response literature', COUPLED_CHECKPOINT/'check_context.py', []),
                ('axial metric and kinetic reduction', FRONT_CHECKPOINT/'check_axial.py', []),
                ('triangular kernels for the exterior scan', FRONT_CHECKPOINT/'check_inverse.py', []),
                ('local elimination for mixed exterior profiles', FRONT_CHECKPOINT/'check_sharp.py', []),
                ('velocity rings and four calibrated probes', FRONT_CHECKPOINT/'check_rings.py', []),
                ('first tidal coefficients and gain errors', FRONT_CHECKPOINT/'check_signals.py', []),
                ('interval bounds on the three launch radii', FRONT_CHECKPOINT/'check_bounds.py', []),
                ('independent particle integration for the exterior tests', FRONT_CHECKPOINT/'check_particle.py', []),
                ('frozen response and recovery from a velocity measure', FRONT_CHECKPOINT/'check_null.py', []),
                ('null projection and exterior signal literature', FRONT_CHECKPOINT/'check_context.py', []),
                ('finite delay transport of a prescribed axial pulse', FRONT_CHECKPOINT/'check_transport.py', []),
                ('Einstein identities and pressure inversion', PHASE_CHECKPOINT/'check_sphere.py', []),
                ('positive distributions on the Buchdahl metric', PHASE_CHECKPOINT/'check_buchdahl.py', []),
                ('isotropic pressure and literature review', PHASE_CHECKPOINT/'check_context.py', []),
                ('independent integration in areal radius', PHASE_CHECKPOINT/'check_profile.py', []),
                ('direct phase space and radial transport comparison', PHASE_CHECKPOINT/'check_replay.py', []),
                ('sharp angular degree threshold', PHASE_CHECKPOINT/'check_moments.py', []),
                ('minimal sign changes by Jacobi profiles', PHASE_CHECKPOINT/'check_nodes.py', []),
                ('tidal derivatives and the velocity hierarchy', PHASE_CHECKPOINT/'check_higher.py', []),
                ('attainable tangential profiles and weighted norm', PHASE_CHECKPOINT/'check_range.py', []),
                ('three stations and affine calibration drift', PHASE_CHECKPOINT/'check_design.py', []),
                ('radial frequency shifts and round trip times', PHASE_CHECKPOINT/'check_light.py', []),
                ('scalar reflection and transmission fronts', ORBIT_CHECKPOINT/'check_front.py', []),
                ('scalar stress and independent particle fluxes', ORBIT_CHECKPOINT/'check_reciprocity.py', []),
                ('finite mass shear and scalar limits', ORBIT_CHECKPOINT/'check_shear.py', []),
                ('orbit sums and residue ranks', ORBIT_CHECKPOINT/'check_sum.py', []),
                ('independent exponential grid for the shear data', ORBIT_CHECKPOINT/'check_grid.py', []),
                ('interval signs and finite transmission crossing', ORBIT_CHECKPOINT/'check_zero.py', []),
                ('stationary tides on two numerical grids', TIDAL_CHECKPOINT/'check_tides.py', []),
                ('transmission with unknown relaxation parameters', TIDAL_CHECKPOINT/'check_relaxation.py', []),
                ('independent elimination from the two transmitted histories', TIDAL_CHECKPOINT/'check_independent.py', []),
                ('return laws and the triangular integral equation', TIDAL_CHECKPOINT/'check_return.py', []),
                ('second calculation of the three angular coefficients', TIDAL_CHECKPOINT/'check_three.py', []),
                ('exceptional rate pair by triangular matrices', TIDAL_CHECKPOINT/'check_resonance.py', []),
                ('quiet cloud and moving receiver at three degrees', QUIET_CHECKPOINT/'check_wall.py', []),
                ('receiver refinement and failed recovery across grids', QUIET_CHECKPOINT/'check_wall.py', ['--fine']),
                ('early reflection and two quadrature orders', QUIET_CHECKPOINT/'check_echo.py', []),
                ('two angular degrees and the full moment recurrence', QUIET_CHECKPOINT/'check_theory.py', []),
                ('degree twenty receiver contrast for six initial clouds', SCALAR_MATTER_CHECKPOINT/'check_measure.py', []),
                ('recovery from a separately evolved mixture', SCALAR_MATTER_CHECKPOINT/'check_mixture.py', []),
                ('spatial and time refinement of the receiver contrast', SCALAR_MATTER_CHECKPOINT/'check_refine.py', []),
                ('dust transmission and expansion moments for stress differences', SCALAR_MATTER_CHECKPOINT/'check_response.py', []),
                ('material boundary estimates and constrained variations', SCALAR_MATTER_CHECKPOINT/'check_edge.py', []),
                ('sourced scalar master equation from Einstein components', SCALAR_MATTER_CHECKPOINT/'check_einstein.py', []),
                ('independent characteristic integration of the matter source', SCALAR_MATTER_CHECKPOINT/'check_integral.py', []),
                ('scalar compression ambiguity and local evolution', MEDIUM_CHECKPOINT/'check_scalar.py', []),
                ('short pulses at the arrival diagonal', MEDIUM_CHECKPOINT/'check_diagonal.py', []),
                ('two angular modes and optical consistency bounds', MEDIUM_CHECKPOINT/'check_identify.py', []),
                ('characteristic cells and direct shear differences', MEDIUM_CHECKPOINT/'check_transport.py', []),
                ('finite mass wave transmission and signed traces', MEDIUM_CHECKPOINT/'check_finite.py', []),
                ('wave grid and source refinement', MEDIUM_CHECKPOINT/'check_refine.py', []),
                ('radial dynamics and static optical delay', BUDGET_CHECKPOINT/'check_static_cloud.py', []),
                ('matched spherical clocks and donor retuning', BUDGET_CHECKPOINT/'check_timing.py', []),
                ('full source evolution against a shrinking domain', BUDGET_CHECKPOINT/'check_pulse.py', []),
                ('dominant energy condition across all angles', BUDGET_CHECKPOINT/'check_envelope.py', []),
                ('seventeen tail lengths at fixed duration', BUDGET_CHECKPOINT/'check_scan.py', []),
                ('thin tail rates and mass coefficients', BUDGET_CHECKPOINT/'check_tail.py', []),
                ('finite source budgets and timing distortions', BUDGET_CHECKPOINT/'check_budget.py', []),
                ('phase locking with bounded sensitivity', SYNC_CHECKPOINT/'check_locking.py', []),
                ('material response at two activation scalings', SYNC_CHECKPOINT/'check_limit.py', []),
                ('angular synthesis, endpoint cancellation and interpolation', SYNC_CHECKPOINT/'check_angles.py', []),
                ('phase reference, waveform loss and switch tradeoff', SYNC_CHECKPOINT/'check_quantum.py', []),
                ('narrow band shear and radial transformations', SYNC_CHECKPOINT/'check_narrow.py', []),
                ('shared gate and first correction through both boundaries', SYNC_CHECKPOINT/'check_prediction.py', []),
                ('local material prediction, convergence and radial offsets', SYNC_CHECKPOINT/'check_local.py', []),
                ('spatial changes and band cost', SYNC_CHECKPOINT/'check_design.py', []),
                ('finite duration stress rates in three launch designs', SYNC_CHECKPOINT/'check_stress.py', []),
                ('finite source mass from two angles and stress rates', SYNC_CHECKPOINT/'check_mass.py', []),
                ('spatial energy and conserved pressure at two edges', EMITTER_CHECKPOINT/'check_tension.py', []),
                ('local oscillator spectrum and time evolution', EMITTER_CHECKPOINT/'check_clocks.py', []),
                ('translation through the dust and amplitude optimization', EMITTER_CHECKPOINT/'check_delay_response.py', []),
                ('preparation and free replay from two choices of initial data', INCIDENT_CHECKPOINT/'check_transport.py', []),
                ('interior replay at degrees two and forty-eight', INCIDENT_CHECKPOINT/'check_angular.py', []),
                ('reconstruction and forward tests with 16,384 oscillators', CAUSAL_CHECKPOINT/'check_experiment.py', []),
                ('one-sided derivatives of the inverse wave at saturation', CAUSAL_CHECKPOINT/'check_jump_trace.py', []),
                ('cubic return of the rate at three angular degrees', CAUSAL_CHECKPOINT/'check_reappearance.py', []),
                ('smooth trigger and the limiting third derivative of the profile', CAUSAL_CHECKPOINT/'check_gate.py', []),
                ('nonlinear angular Taylor evolution and scale of the interval', REACH_CHECKPOINT/'check_series.py', []),
                ('independent direct oscillator and conserved momentum evolution', REACH_CHECKPOINT/'check_second.py', []),
                ('evolution after a prescribed preparation with nonzero energy', REACH_CHECKPOINT/'check_prepared.py', []),
                ('uniform marker change by independent rotating coordinates', MEMORY_CHECKPOINT/'uniform.py', []),
                ('finite memory and exponential controls at degree 2', MEMORY_CHECKPOINT/'replay.py', ['2']),
                ('finite memory and exponential controls at degree 12', MEMORY_CHECKPOINT/'replay.py', ['12']),
                ('finite memory and exponential controls at degree 20', MEMORY_CHECKPOINT/'replay.py', ['20']),
                ('finite memory and exponential controls at degree 48', MEMORY_CHECKPOINT/'replay.py', ['48']),
                ('paired uniform perturbations and causal timing', PULSE_CHECKPOINT/'controls.py', []),
                ('vacuum continuation of the marker perturbation', PULSE_CHECKPOINT/'transfer.py', []),
                ('moving donor and material response through the first turn', RETURN_CHECKPOINT/'coupled.py', []),
                ('coupled scalar gravity and material evolution on a null triangle', SCALAR_CHECKPOINT/'characteristics.py', []),
                ('moving shell clocks and causal paths', TENSOR_CHECKPOINT/'paths.py', []),
                ('ray compression and packet energy transfer', TENSOR_CHECKPOINT/'packets.py', []),
                ('exponential reservoir at two resolutions', BATH_CHECKPOINT/'bath.py', []),
                ('independent conformal time reservoir evolution', BATH_CHECKPOINT/'radau.py', []),
                ('one oscillator and later extrema', BATH_CHECKPOINT/'single.py', []),
                ('canonical pair and independent energy return', BATH_CHECKPOINT/'direct.py', []),
                ('spectral mean and vacuum variance', BATH_CHECKPOINT/'spectrum.py', []),
                ('delayed exchange and retuning with LSODA', RESPONSE_CHECKPOINT/'response.py', []),
                ('physical response without assigned tracker energy', RESPONSE_CHECKPOINT/'radau.py', []),
                ('Radau with positive mismatch energy', RESPONSE_CHECKPOINT/'positive.py', []),
                ('matched first events and turn times', RESPONSE_CHECKPOINT/'check_comparison.py', []),
                ('sensor lag from first light', RESPONSE_CHECKPOINT/'sensor.py', []),
                ('comoving replay of the sensor split', RESPONSE_CHECKPOINT/'check_split.py', []),
                ('local release at two resolutions and delayed controls', AUTONOMOUS_CHECKPOINT/'autonomous.py', []),
                ('independent comoving Radau trajectories and long expansion', AUTONOMOUS_CHECKPOINT/'independent.py', []),
                ('static barriers and matched displacement tests', AUTONOMOUS_CHECKPOINT/'test_pretrigger.py', []),
                ('curvature and magnetic amplitude at cutoff', AUTONOMOUS_CHECKPOINT/'gauge_sample.py', []),
                ('capped receiver and finite release at two resolutions', COHERENT_CHECKPOINT/'receiver.py', []),
                ('independent Radau comparison and thermal swaps', COHERENT_CHECKPOINT/'receiver_independent.py', []),
                ('local thermal contact and duration scaling', COHERENT_CHECKPOINT/'check_contact.py', []),
                ('thermal transitions in the coupling cap', COHERENT_CHECKPOINT/'check_contact_caps.py', []),
                ('two shared templates and shifted pulses on the wall clock', COHERENT_CHECKPOINT/'templates.py', []),
                ('one or both amplitudes released on a fixed schedule', COHERENT_CHECKPOINT/'fixed.py', []),
                ('donor-clock capture and staged release', COHERENT_CHECKPOINT/'simulate_two.py', []),
                ('long expansion in logarithmic radius and constraint comparison', COHERENT_CHECKPOINT/'long_run.py', []),
                ('driven physical energy comparison', DRIVE_CHECKPOINT/'drive.py', []),
                ('driven comoving energy and first-light comparison', DRIVE_CHECKPOINT/'drive_independent.py', []),
                ('donor sign and response time versus waveform overlap', DRIVE_CHECKPOINT/'overlap.py', []),
                ('longitudinal attenuation on a moving sphere', COMPRESSION_CHECKPOINT/'modes.py', []),
                ('complex-step harmonic derivatives and first correction', COMPRESSION_CHECKPOINT/'harmonic_independent.py', []),
                ('finite response for seventeen inputs and varied preparations', COMPRESSION_CHECKPOINT/'finite.py', []),
                ('independent comoving finite-response integration', COMPRESSION_CHECKPOINT/'finite_independent.py', []),
                ('early pressure and the heat carrier for seventeen inputs', MATERIAL_CHECKPOINT/'material.py', []),
                ('independent transverse inertia and echo arrival', MATERIAL_CHECKPOINT/'kinetic_independent.py', []),
                ('first reflected launch pulse in conformal time', MATERIAL_CHECKPOINT/'reflection.py', []),
                ('independent donor-time propagation of the first pulse', MATERIAL_CHECKPOINT/'return_independent.py', []),
                ('first echo and fourteen signed reply tests', ECHO_CHECKPOINT/'response.py', []),
                ('independent reservoir energy and displacement calculation', ECHO_CHECKPOINT/'check_independent.py', []),
                ('wave capture, two expansion histories and the first echo', WAVE_CHECKPOINT/'simulate.py', []),
                ('six pulse cases',cp/'fermion_portal/benchmark.py',[]),
                ('separate rotated-basis Radau review',cp/'fermion_portal/independent_review.py',[]),
                ('pressure and force at 23 transfer states', COMPRESSION_CHECKPOINT/'transfer.py', []),
                ('mixed preparations and a failed inverse across grids', SCALAR_MATTER_CHECKPOINT/'check_preparation.py', []),
            ])
        for name,script,extra in stages:
            flags=['-B']
            if name=='baseline optimized semantic comparison':flags+=['-O']
            command=[sys.executable,*flags,str(work/script),*extra]
            receipt_name = REPLAY_RECEIPTS.get(script)
            if receipt_name:
                generated = work / ('replay-' + receipt_name)
                command.extend(['--output', str(generated)])
            run=subprocess.run(command,cwd=(work/script).parent,text=True,capture_output=True,timeout=1200)
            result={'name':name,'script':script.as_posix(),'python_flags':flags,'exit_code':run.returncode,'stdout':run.stdout.strip()}
            if receipt_name and run.returncode == 0:
                published = script.parent / receipt_name
                check_replayed_receipt(generated, ROOT / published)
                result['matched_receipt'] = published.as_posix()
            results.append(result)
            print(name+': '+('PASS' if run.returncode==0 else 'FAIL'),flush=True)
            if run.returncode:
                print(run.stderr,file=sys.stderr)
                raise SystemExit(run.returncode)
        import numpy, sympy, mpmath
        environment={'python':platform.python_version(),'numpy':numpy.__version__,'sympy':sympy.__version__,'mpmath':mpmath.__version__,'platform':platform.system()+' '+platform.machine()}
        if args.full:
            import scipy
            environment['scipy']=scipy.__version__
        numerical={}
        if args.full:
            for key,rel in [('benchmark','fermion_portal/BENCHMARK_RESULTS.json'),('separate_review','fermion_portal/INDEPENDENT_REVIEW_RESULTS.json')]:
                numerical[key]=json.loads((work/cp/rel).read_text())
        release=json.loads((ROOT/'PUBLIC_MANIFEST.json').read_text())['release']
        report={'release':release,'status':'PASS','utc_completed':datetime.now(timezone.utc).isoformat(),'mode':'full' if args.full else 'quick','environment':environment,'payload_files_verified':count,'stages':results,'scientific_scope':'Declared tree/conditional algebra, one seed polynomial, local operator representative, sourced-contact and field-redefinition identities, one-hypercharge-leg transverse UV residue, literal action signs, restricted transverse tensor space and sourced flavor/current identities, seven-diagram two-hypercharge-leg UV pole matched to that action, unintegrated Ward controls, one-W weak-index and triangle matching, restricted neutral-photon pole cancellation, combined hypercharge source packet with off-shell equation-residual certificate, explicit selected first-order field substitutions and independent Grassmann action audit, original neutral quadratic projection with canonical pole/source transport, declared dimension-six times dimension-five contact benchmark and independent component audit, ordered two-W/mixed-BW pole integration with independent angular checks, thirty-three integrated three-gauge matter diagrams with independent exact cubature and per-diagram cross-route comparison, matrix-curvature functional Ward checks, restricted gauge-multiplicity degree closure and local neutral charged-weak projection, selected matrix electroweak source reduction with indexed real weak-field changes, combined weak-flavor Grassmann projection and current descendants, local differential normalization of the actual packet with explicit interaction remainder and differential mass-source transport, independent algebraic active and retained-mass strength sectors with ordered source transport, spectator-current Lorentz and weak invariant bases with identical-lepton Fierz flavor routing, separate current component-rank and formal source reconstruction, symmetric-seed flavor-image constraints and sharp relative algebraic source norm bound, selected all-field source-to-normalizing bridge with off-shell scalar-tadpole Hessian, independent neutral Grassmann full-action comparison, scalar gauge-current IBP and sourced-EOM transport, independent scalar invariant/component audit, charged-lepton and quark spectator Yukawa substitutions, curvature derivative-placement invariant spaces and source-preserving row transport, complete declared neutrino-source active field-content projection with independent Fourier/Grassmann audit, noncommuting projection and scalar-current EOM map, complex-Majorana sourced recurrences and flavor-coordinate covariance, independently integrated pure-neutrino-Yukawa renormalizable field/mass poles, proper cubic-vertex UV control and known restricted parameter-running benchmark, seed external-field pole and canonical-epsilon RG contribution only (not its full anomalous dimension), exhaustive seed/two-Yukawa proper topology and derivative placements, independently integrated primitive four-lepton and four-Higgs derivative/potential poles with retained Majorana masses, normalized primitive flavor image and projected Green-coordinate RG inputs with source-retaining scalar phase transport, independently evaluated mixed lepton/Higgs Majorana-mass UV pole and selected source-preserving action identity, correlated scalar/lepton phase source transport and rank-dependent Yukawa source obstruction in the selected action coordinates, selected real lepton/scalar normalization with retained potential, Yukawa, probe and conditional dimension-five source terms, and the nonzero scalar field-space curvature of its residual two-derivative metric under derivative-free scalar reparametrizations, common source-counterterm/matter-loop signs with a selected joint classical map, neutral mass/probe and scalar-background transport, ordinary-field tree-seed closure and canonical-dimension/lepton-spurion/bare-mu grading of distinct sectors, subtracted spacelike momentum dependence for one four-lepton triangle, independent Euclidean angular integration and a one-channel Fierz convention with its finite local shift, cancellation criterion by distinct positive sterile mass and a zero-residue finite-response witness, the on-shell four-lepton two-scalar discontinuity at one seed and two neutrino Yukawas with an independent phase-space calculation, reciprocal sterile-mass cancellations in its identical weak-component projection, and a conditional lower bound on the mean of forward and inverse flavor-transition rates in the stable gaugeless benchmark, the independent dimension-five insertion in the on-shell four-lepton triangle, multi-energy reciprocal-rate bounds with a shared complex coefficient, on-shell scalar-pair contact projection, a four-energy single-direction rate test with constant and linear local terms, and tree matching, a two-scalar cut, heavy-mass truncation bounds and independent dispersive and direct evaluations of the finite four-lepton box and its rate in a specified renormalizable two-pair Majorana model, one-loop evolution of its tuned mass moments, the electron-flavor dimension-five matching audit, the scalar quartic correction at zero external momentum, the leading rate response to a change in Yukawa ratio, scalar quartic rescattering in the four-lepton amplitude, and a finite-detuning consistency test using three reciprocal mean rates and a directional difference, the pole-normalized charged scalar spectrum and its three-particle cut, its finite scalar propagator insertion in the four-lepton rate, the renormalization-scale logarithm of the pure-Yukawa amplitude, the near-threshold bound on regular three-body tree terms, the full three-body cut below the next singlet threshold, and continuum contributions to the four-rate consistency test, the complete fixed-order pure-Yukawa two-loop s-channel absorptive amplitude between the first two thresholds in the four-singlet model, the first two nonanalytic terms of its real angular average immediately below threshold, and the one-loop sterile pole shift opening a parametrically narrow scalar decay, neutral spectator production on a specified closed-wall background, high-frequency occupation bounds, a local singlet decay model for a prepared population and the cold-state capacity of three charged fermion species, inherited scalar comparisons and prescribed-background dynamics, reciprocal junctions, pressure variation and conditional late dynamics of a homogeneous shell. Full mode includes 17 pulse mixtures, a comparison of two reservoir interactions, conditional tests of the delayed echo with two radial fluxes and an alternative volume interaction. The material study tests transverse inertia, a heat carrier and twelve matched first-pulse runs. The compression study checks the earlier outgoing law and a separate finite-response model. The driven material analysis tests homogeneous preparation from vacuum, contraction and necessary conditions for an alternative release. The coherent receiver analysis tests capture, a finite turn, accelerated expansion and eventual recollapse under specified homogeneous equations. The autonomous receiver tests local release and sensitivity to initial displacements in the homogeneous shell model. The response analysis tests delayed sensing, finite exchange and the pressure cost of waiting through the first turn or exclusion. The oscillator study bounds the first turn with a finite internal reservoir and tests the local sound speed of a separate field interpretation. The tensor study bounds linear wave energy with a moving dust donor and proves expansion through an internal oscillator recurrence under the specified conditions. The net work study includes finite mixtures without any common oscillator period and bounds net exchange in the first return window. The scalar study includes local analytic volume reversals, constrained gravity and material perturbations, and a numerical characteristic comparison. The pulse and return study includes a linear dust interface, a local inverse problem and a four-degree comparison with vacuum continuation. The finite memory study compares two linear response laws and tests the role of phase in nonlinear initial data. The local contraction study corrects the radiation label and compares nonlinear evolutions with specified gravitational data. The incoming wave study tests a fixed-degree linear inverse, a trigger regularity obstruction, restricted homogeneous and material trajectories and freely specified local tides. The source study tests linear propagation and stress constraints with prearranged initial data. The prescribed particle redistribution is not a closed dynamics. The internal clock study tests a deliberately prepared source on a fixed background, its linearized equations and sensitivity to delay. The shared trigger calculation presumes a common angular seed, material law and timing in a linear five-dimensional model. The full pulse study estimates linear source costs and separately tests spherical timing at finite mass. The tensor wave study tests propagation and mass inference separately from the scalar expansion. The scalar matter comparison keeps only the mixed difference at fixed degree. Quiet cloud uniqueness presumes exact paired histories and binary slopes. The local tidal experiment assumes a shared relaxation law and a matched control. The finite mass orbit results cover five tensor patterns on a static interval. The four-dimensional velocity tests assume a static sphere and calibrated interior initial data. The exterior signal describes linear response to an internal quadrupole preparation. The coupled calculation covers first arrival in linear theory. No finite-photon prediction, complete physical matching, independent human peer review or empirical validation.','publication_replay_assertions_active':True,'temporary_copy_used':True,'numerical_results':numerical}
        if args.output:
            args.output.parent.mkdir(parents=True,exist_ok=True)
            args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(f'All {len(results)+1} stages passed; shipped files unchanged.',flush=True)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
