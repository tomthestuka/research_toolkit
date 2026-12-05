import contextlib
import io
import os
import tempfile
import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from xspec import AllData, AllModels, Fit, Model, Plot, Xset

_IXPEOBSSIM_CALDB = '/ixpeobssim/caldb/'


def resolve_response(name: str) -> str:
    """The response file a spectrum header names, as this environment reads it.

    An absolute name under an ``ixpeobssim/caldb/`` tree (ixpeobssim writes its
    own CALDB path into the PHA files it bins) is read inside the installed
    ixpeobssim's CALDB (``ixpeobssim.IXPEOBSSIM_CALDB``) at the same relative
    path, whether or not the named file exists: a toolkit call runs in its
    package's environment, so its responses are that environment's. When the
    installed CALDB lacks the file, :class:`FileNotFoundError` names both
    paths. Any other name (empty, ``none``, relative, or outside such a tree)
    is returned as written.
    """
    name = str(name).strip()
    if not os.path.isabs(name) or _IXPEOBSSIM_CALDB not in os.path.normpath(name) + '/':
        return name
    import ixpeobssim

    relative = (os.path.normpath(name) + '/').rsplit(_IXPEOBSSIM_CALDB, 1)[1].rstrip('/')
    installed = os.path.join(ixpeobssim.IXPEOBSSIM_CALDB, relative)
    if not os.path.isfile(installed):
        raise FileNotFoundError(
            f'{installed} does not exist: the installed ixpeobssim has no copy of {name}')
    if os.path.realpath(installed) == os.path.realpath(name):
        return name  # the installed file, under another spelling of its path
    return installed


def responses_used(lines: list[str]) -> str:
    """The text naming the responses :func:`assign_responses` read from the installed CALDB in
    place of the headers' (its root once, then one line per file); empty when there are none."""
    if not lines:
        return ''
    import ixpeobssim

    return (f'Responses read from the installed ixpeobssim CALDB {ixpeobssim.IXPEOBSSIM_CALDB} '
            'in place of the files the headers name:\n' + '\n'.join(lines))


def assign_responses(spec_index: int, pha: str) -> list[str]:
    """Give XSPEC spectrum *spec_index*, loaded from *pha*, the RESPFILE and
    ANCRFILE its header names as :func:`resolve_response` reads them.

    A resolved name that differs from the header's is assigned here (the ARF
    again after a new RMF; XSPEC loads a spectrum whose header names a missing
    response with none). Returns one ``Response:`` line per name read
    elsewhere than its header says, for the caller to print; empty when the
    header's names are used as written.
    """
    header = fits.getheader(pha, 'SPECTRUM')
    named = {k: str(header.get(k, '')).strip() for k in ('RESPFILE', 'ANCRFILE')}
    found = {k: resolve_response(v) for k, v in named.items()}
    if found == named:
        return []
    if found['RESPFILE'] != named['RESPFILE']:
        AllData(spec_index).response = found['RESPFILE']
    if found['ANCRFILE'] and found['ANCRFILE'].lower() != 'none':
        AllData(spec_index).response.arf = found['ANCRFILE']
    import ixpeobssim

    return [f'Response: {os.path.basename(pha)} {k}: {os.path.relpath(found[k], ixpeobssim.IXPEOBSSIM_CALDB)}'
            for k in named if found[k] != named[k]]


def load_data(
    epoch: dict,
    ixpe: dict | list | None = None,
    nicer: dict | list | None = None,
    nustar: dict | list | None = None,
    ixpe_erange: list[float] = [2.0, 8.0],
    nicer_erange: list[float] = [0.22, 15.0],
    nustar_erange: list[float] = [4.0, 50.0],
    nustar_use_bkg: bool = False,
    clear_existing: bool = True,
    chatter: bool = False,
    staged: str | None = None,
) -> dict:
    """Load spectra for one epoch into XSPEC.

    Instruments are loaded in *epoch* key order, so the key order sets the
    data-group numbering.  **Load IXPE first** so IXPE DU1 becomes data group 1:
    the polarized fit models (``plabs`` / ``polconst``) anchor their default
    cross-group links to DG1, which must be a polarization-bearing (IXPE I/Q/U)
    group — anchoring DG1 to a Stokes-I-only spectrum (NuSTAR/NICER) makes the
    fit diverge.  Recommended order: IXPE → NICER → NuSTAR, i.e. IXPE DU1/DU2/DU3
    → groups 1/2/3, NICER → next groups, NuSTAR FPMA/FPMB → last groups.
    Instruments absent from *epoch* are silently skipped (e.g. no IXPE → the
    first present instrument becomes DG1).

    Note: this DG/load order is independent of ``fit_*``'s ``spec_pref``, which
    selects the cross-calibration *reference* group (default NuSTAR) whose
    ``constant.factor`` is frozen to 1 — a different concept from which
    instrument is DG1.

    For IXPE each detector unit contributes three consecutive spectra
    (Stokes I, Q, U).  The Q and U gain slopes are linked to the
    corresponding DU's I gain slope to enforce a shared calibration.

    Parameters
    ----------
    epoch : dict
        Single-epoch sub-dict from ``epoch.epoch``, e.g. ``epoch.epoch['E5']``.
        Expected keys: ``'IXPE'``, ``'NICER'``, ``'NuSTAR'`` (each a list of
        obs-ID strings) and ``'STATE'``.  Only one IXPE observation per epoch
        is supported.
    ixpe : dict or list or None
        The record (``{store, bucket, key, version_id}``) of the store product
        holding the epoch's IXPE spectra: the Stokes I/Q/U source and background
        PHA1 files per detector unit (found by ``red_ixpe.spectra`` anywhere
        in the product), one record per ObsID in *epoch* order.  Required when ``'IXPE'`` is in *epoch*.
    nicer : dict or list or None
        The record(s) of the product(s) holding each NICER ObsID's spectrum,
        responses and background, in *epoch* order: ``nicer_spect``'s product
        (``spect/<obsid>/...``: ``nicerl3-spect``'s outputs in ``xti/event_cl/``,
        made from ``nicer_l2``'s level-2 product, with the SCORPEON model script),
        and no other (an archive download or a level-2 product is refused before
        staging); ``NICER.products`` finds them.  The SCORPEON model attaches by
        :func:`load_scorpeon`, the spectrum fits with cstat, and
        :func:`freeze_scorpeon_low_energy` applies the thread's freezes.  Required
        when ``'NICER'`` is in *epoch*.
    nustar : dict or list or None
        The record(s) of the product(s) holding each NuSTAR ObsID's grouped
        spectra, backgrounds, RMFs and ARFs (``products/``), in *epoch* order.
        Required when ``'NuSTAR'`` is in *epoch*.
    ixpe_erange : list[float]
        [lo, hi] energy range in keV to *notice* for IXPE (default 2–8 keV).
    nicer_erange : list[float]
        [lo, hi] energy range in keV to *notice* for NICER (default 0.22–15
        keV, the NICER thread's recommended range, all the channels
        ``nicerl3-spect`` marks good); a range outside ``NICER.BAND``
        (0.22–15.01 keV) raises :class:`ValueError`.
    nustar_erange : list[float]
        [lo, hi] energy range in keV to *notice* for NuSTAR (default 4–50 keV).
        The three defaults equal the manifest's declared defaults (a test reads both), so a call
        that leaves a range out records the range it ran with.
    nustar_use_bkg : bool
        If True, load the NuSTAR background spectrum.  Disabled by default
        because clean background regions are often unavailable for Cyg X-1.
    clear_existing : bool
        If True (default), call ``AllData.clear()`` and ``AllModels.clear()``
        before loading new spectra.  If False, the spectra are added after
        those the session holds (new data groups and indices), so the first
        instrument loaded is data group 1 only on a cleared session.
    chatter : bool
        If True, print file paths and per-instrument loading summaries.
    staged : str or None
        The folder records are staged into (``storelib.stage_in``); default
        a new temporary folder (``load_data-staged-*``), kept for the session,
        whose files XSPEC and the mark read.  NICER and NuSTAR copies are
        writable: their spectra's ``XFLT0001`` keyword is set in the copy.

    Returns
    -------
    dict
        Uniform nested dict of XSPEC spectrum indices keyed by instrument →
        observation ID → detector.  Only instruments present in *epoch*
        appear.  Each NuSTAR FPM, each NICER obs, and each IXPE DU occupies
        its own data group; DGs are assigned consecutively from 1 with no
        gaps (recover a DG via ``AllData(spec_idx).dataGroup``)::

            {
                'IXPE': {
                    '<obsid>': {
                        'DU1': [1,  2,  3],
                        'DU2': [4,  5,  6],
                        'DU3': [7,  8,  9],
                    },
                },
                'NICER': {
                    '<obsid>': {'mpu7': [10]},
                },
                'NuSTAR': {
                    '<obsid>': {'FPMA': [11], 'FPMB': [12]},
                },
            }

        IXPE per-DU lists are ordered ``[I, Q, U]``.  NuSTAR FPM labels
        follow alphabetical (sorted) filename order.  One more key, ``'mark'``,
        holds :func:`session_mark` of the session as this call left it: the fit,
        status and plot tools take this dict and run only while the session
        still holds that data (:func:`check_mark`).
    """
    import red_ixpe as _red_ixpe
    import NICER as _NICER
    import NuSTAR as _NuSTAR

    if 'NICER' in epoch:
        lo, hi = nicer_erange
        if not _NICER.BAND[0] <= lo < hi <= _NICER.BAND[1]:
            raise ValueError(f'nicer_erange: notice a range within {_NICER.BAND[0]}-{_NICER.BAND[1]} keV, the '
                             f'channels nicerl3-spect marks good (its noticerange 22:1500); got {nicer_erange}')
    staged = staged or tempfile.mkdtemp(prefix='load_data-staged-')
    folders = {inst: _staged_folders(inst, epoch.get(inst) or [], records, staged, read_only=(inst == 'IXPE'),
                                     kind=_NICER.KIND if inst == 'NICER' else None,
                                     check=_NICER.check_spect if inst == 'NICER' else None)
               for inst, records in (('IXPE', ixpe), ('NICER', nicer), ('NuSTAR', nustar)) if inst in epoch}

    if clear_existing:
        AllData.clear()
        AllModels.clear()

    result = {}
    resolved = []   # responses read from the installed ixpeobssim, printed at the end
    # Running 1-based XSPEC spectrum and data-group counters, after what the session already holds
    # (nothing once cleared), so a load with clear_existing=False adds to it.
    spec_index = AllData.nSpectra + 1
    grp = AllData.nGroups + 1

    for inst in epoch:

        # ------------------------------------------------------------ NuSTAR
        if inst == 'NuSTAR':
            FPM_LABELS = ['FPMA', 'FPMB']
            result['NuSTAR'] = {}
            for obs, folder in zip(epoch['NuSTAR'], folders['NuSTAR']):
                src_lst, bkg_lst = _NuSTAR.pha(obs, folder, chatter=chatter)
                rmf_lst = _NuSTAR.rmf(obs, folder, chatter=chatter)
                arf_lst = _NuSTAR.arf(obs, folder, chatter=chatter)

                for f in src_lst:
                    with fits.open(f, mode='update') as hdul:
                        hdul['SPECTRUM'].header['XFLT0001'] = 'Stokes:0'

                obs_result = {}
                for fpm, f_src, f_bkg, f_rmf, f_arf in zip(
                        FPM_LABELS, src_lst, bkg_lst, rmf_lst, arf_lst):
                    AllData(f'{grp}:{spec_index} {f_src}')
                    if nustar_use_bkg:
                        AllData(spec_index).background = f_bkg
                    AllData(spec_index).response = f_rmf
                    AllData(spec_index).response.arf = f_arf
                    AllData(spec_index).ignore(
                        f'**-{nustar_erange[0]} {nustar_erange[1]}-**')
                    obs_result[fpm] = [spec_index]
                    spec_index += 1
                    grp += 1  # one DG per NuSTAR FPM

                result['NuSTAR'][obs] = obs_result
                if chatter:
                    print(f'Loaded NuSTAR {obs}: {obs_result}')

        # ------------------------------------------------------------- NICER
        elif inst == 'NICER':
            result['NICER'] = {}
            for obs, folder in zip(epoch['NICER'], folders['NICER']):
                found = _NICER.products(obs, folder)
                if chatter:
                    print(f'NICER {obs} products: {found}')

                with fits.open(found['pha'], mode='update') as hdul:
                    hdul['SPECTRUM'].header['XFLT0001'] = 'Stokes:0'

                # The SCORPEON threads' load order: data, response, ARF, then the background. Their
                # "ignore bad" drops the channels nicerl3-spect flags outside its noticerange (0.22-15.01
                # keV); nicer_erange notices the range here (PyXspec 6.37.1 refuses the load script's
                # per-spectrum ignore("bad"), and AllData.ignore("bad") would reach every instrument).
                AllData(f'{grp}:{spec_index} {found["pha"]}')
                AllData(spec_index).response = found['rmf']
                AllData(spec_index).response.arf = found['arf']
                load_scorpeon(found['background'], spec_index, obs)
                # The thread: "Use the Poisson statistics ("cstat" or "pgstat") during fitting"; cstat
                # for this spectrum alone (pgstat needs a background spectrum; IXPE's Q and U keep chi).
                Fit.statMethod = f'cstat {spec_index}'
                print(f'NICER {obs}: spectrum {spec_index} fits with cstat (Poisson), as the NICER '
                      'thread advises for a SCORPEON background model')
                AllData(spec_index).ignore(
                    f'**-{nicer_erange[0]} {nicer_erange[1]}-**')
                frozen = freeze_scorpeon_low_energy(spec_index, nicer_erange[0])
                if frozen:
                    print(f'NICER {obs}: SCORPEON parameters frozen below {nicer_erange[0]} keV '
                          f'(the NICER thread\'s rule): {", ".join(frozen)}')
                result['NICER'][obs] = {'mpu7': [spec_index]}
                if chatter:
                    print(f'Loaded NICER {obs}: group {grp}, spec {spec_index}')
                spec_index += 1
                grp += 1  # one DG per NICER obs

        # -------------------------------------------------------------- IXPE
        elif inst == 'IXPE':
            if len(epoch['IXPE']) > 1:
                raise NotImplementedError(
                    "load_data currently supports only one IXPE observation per epoch; "
                    f"got {epoch['IXPE']}.")

            obs = epoch['IXPE'][0]
            ixpe_src, ixpe_bkg = _red_ixpe.spectra(folders['IXPE'][0], obs)
            if chatter:
                print(f'IXPE {obs} spectra: {ixpe_src} {ixpe_bkg}')

            DU_LABELS = ['DU1', 'DU2', 'DU3']
            ixpe_obs_result = {}

            for du_idx, du_label in enumerate(DU_LABELS):
                f_src_i = ixpe_src[du_idx]
                f_bkg_i = ixpe_bkg[du_idx]
                du_specs = []

                for sto in ('I', 'Q', 'U'):
                    if sto == 'I':
                        f_src_sto, f_bkg_sto = f_src_i, f_bkg_i
                    elif sto == 'Q':
                        f_src_sto = _red_ixpe.get_pha_q(f_src_i)
                        f_bkg_sto = _red_ixpe.get_pha_q(f_bkg_i)
                    else:  # U
                        f_src_sto = _red_ixpe.get_pha_u(f_src_i)
                        f_bkg_sto = _red_ixpe.get_pha_u(f_bkg_i)

                    AllData(f'{grp}:{spec_index} {f_src_sto}')
                    AllData(spec_index).background = f_bkg_sto
                    resolved += assign_responses(spec_index, f_src_sto)
                    AllData(spec_index).ignore(
                        f'**-{ixpe_erange[0]} {ixpe_erange[1]}-**')

                    r = AllData(spec_index).response
                    r.gain.slope = 1.0
                    r.gain.offset = 0.0
                    r.gain.offset.frozen = True
                    if sto in ('Q', 'U'):
                        r.gain.slope.link = AllData(du_specs[0]).response.gain.slope

                    du_specs.append(spec_index)
                    spec_index += 1

                ixpe_obs_result[du_label] = du_specs  # [I, Q, U]
                if chatter:
                    print(f'Loaded IXPE {du_label}: group {grp}, '
                          f'spectra {du_specs} (I, Q, U)')
                grp += 1  # one DG per DU

            result['IXPE'] = {obs: ixpe_obs_result}

    if resolved:
        print(responses_used(resolved))
    result['mark'] = session_mark()
    return result


#: SCORPEON parameters to freeze when the low energies are ignored, by the lowest energy noticed (keV):
#: "If you ignore 0.5 keV and below, freeze the noise_norm, lhb_em and gal_nh parameters. If you ignore
#: 1.0 keV and below, also freeze the halo_em parameter" (NICER thread "Using SCORPEON Models in XSPEC",
#: https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/scorpeon-xspec/). ``(model name, component
#: suffix, parameter)``: the background script names its models ``nxb`` and ``sky`` and its components
#: ``niscorpv<NN>_<suffix>``; ``noise_norm`` is the noise component's ``norm``.
SCORPEON_LOW_ENERGY = ((0.5, (('nxb', '_noise', 'norm'), ('sky', '_sky', 'lhb_em'), ('sky', '_sky', 'gal_nh'))),
                       (1.0, (('sky', '_sky', 'halo_em'),)))


def load_scorpeon(script: str, spec_index: int, obs: str) -> None:
    """Attach the SCORPEON background model of NICER ObsID *obs* (the PyXspec script ``nicerl3-spect``
    wrote with ``bkgformat=script outlang=python``) to XSPEC spectrum *spec_index*, as the NICER
    threads load it: ``nicer_bkgspect`` set to the spectrum, then the script executed from the folder
    ``nicerl3-spect`` ran from (help ``nicerl3-spect``, "Python Usage": ``exec(open(...).read())``
    after ``from xspec import *``; scorpeon-xspec: "You must run both from the same working
    directory"). The script names its files ``<obsid>/xti/event_cl/...``; *script* lies in the ObsID
    folder's ``xti/event_cl/``, which a link named *obs* reaches from that folder. The script defines
    the background models as XSPEC sources of their own (``nxb``, ``sky``) and sets their a priori
    values, ranges and frozen flags; the source model stays source 1."""
    import xspec

    obs_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(script))))
    run_dir = os.path.join(os.path.dirname(obs_dir), f'.{os.path.basename(obs_dir)}.nicerl3')
    os.makedirs(run_dir, exist_ok=True)
    link = os.path.join(run_dir, obs)
    if not os.path.islink(link):
        os.symlink(obs_dir, link, target_is_directory=True)
    names = {k: getattr(xspec, k) for k in dir(xspec) if not k.startswith('_')}
    names['nicer_bkgspect'] = spec_index
    with open(script, encoding='utf-8') as fh:
        code = compile(fh.read(), script, 'exec')
    here = os.getcwd()
    os.chdir(run_dir)
    try:
        exec(code, names)
    finally:
        os.chdir(here)


def freeze_scorpeon_low_energy(spec_index: int, lowest_kev: float) -> list[str]:
    """Freeze the SCORPEON parameters of spectrum *spec_index*'s data group that the NICER threads
    freeze when the energies at and below 0.5 or 1.0 keV are ignored (:data:`SCORPEON_LOW_ENERGY`),
    for a noticed range starting at *lowest_kev*. Returns the parameters frozen, ``<model>:<component>.
    <parameter>``; a parameter the model lacks raises :class:`ValueError`."""
    group = AllData(spec_index).dataGroup
    frozen = []
    for edge, params in SCORPEON_LOW_ENERGY:
        if lowest_kev < edge:
            continue
        for model, suffix, name in params:
            m = AllModels(group, model)
            comps = [c for c in m.componentNames if c.endswith(suffix) and name in getattr(m, c).parameterNames]
            if len(comps) != 1:
                raise ValueError(f'the SCORPEON model {model} holds no one component *{suffix} with {name}: '
                                 f'{m.componentNames}')
            getattr(getattr(m, comps[0]), name).frozen = True
            frozen.append(f'{model}:{comps[0]}.{name}')
    return frozen


def session_mark() -> str:
    """A hash of the data the XSPEC session holds: for each loaded spectrum, in index order, its
    data group, noticed channels, and the bytes of its spectrum, background, RMF and ARF files (a
    file name that reads no file is hashed as its name). :func:`load_data` returns it as ``'mark'``;
    :func:`check_mark` compares it with the session's."""
    import hashlib
    import json

    def digest(name):
        name = str(name or '').strip()
        if name and os.path.isfile(name):
            h = hashlib.sha256()
            with open(name, 'rb') as fh:
                while chunk := fh.read(1 << 20):
                    h.update(chunk)
            return h.hexdigest()
        return 'name:' + name

    def named(read):
        try:
            return read()
        except Exception:  # no background or response assigned (as audit_paths reads them)
            return None

    rows = []
    for i in range(1, AllData.nSpectra + 1):
        s = AllData(i)
        files = [s.fileName, named(lambda: s.background.fileName), named(lambda: s.response.rmf),
                 named(lambda: s.response.arf)]
        rows.append([i, s.dataGroup, list(s.noticed), [digest(f) for f in files]])
    return hashlib.sha256(json.dumps(rows).encode('utf-8')).hexdigest()


def check_mark(indices) -> None:
    """Raise :class:`ValueError` unless *indices* is a :func:`load_data` result whose ``'mark'``
    equals the session's :func:`session_mark`: the data it names is the data XSPEC holds now."""
    mark = indices.get('mark') if isinstance(indices, dict) else None
    if not isinstance(mark, str) or not mark:
        raise ValueError('pass the indices load_data returned, unchanged: they hold the mark of the data '
                         'it loaded')
    if mark != session_mark():
        raise ValueError('the XSPEC session no longer holds the data these indices name (a later load_data '
                         'or a cleared session changed it); call load_data again and pass its result')


def _fitted(p) -> dict:
    """A parameter's best-fit ``value`` and ``sigma`` (XSPEC's estimate from the last fit)."""
    return {'value': p.values[0], 'sigma': p.sigma}


def _models(dg: int) -> list:
    """The models of data group *dg*, each with the prefix its parameters are named by: the unnamed
    source model (no prefix), then each named model of another source the group holds (``<name>:``, the
    notation XSPEC uses, e.g. a NICER spectrum's SCORPEON background ``nxb:`` and ``sky:``), in source
    order (``AllModels.sources``)."""
    out = [(AllModels(dg), '')]
    for _source, name in sorted(AllModels.sources.items()):
        if not name:
            continue
        try:
            out.append((AllModels(dg, name), f'{name}:'))
        except Exception as exc:
            # XSPEC keeps a named model only for the groups holding a spectrum with a response for its
            # source (a SCORPEON model: its NICER spectrum's group alone).
            if 'No model object exists' not in str(exc):
                raise
    return out


def free_parameters() -> dict:
    """Every free parameter of the session at its best fit, ``{"model": {data group: {
    "<component>.<parameter>": {"value", "sigma"}}}, "response": {spectrum: {"gain.<parameter>":
    {"value", "sigma"}}}}`` (groups and spectra as text): the source model's parameters, a named
    model's as ``<name>:<component>.<parameter>`` (a NICER spectrum's SCORPEON background, ``nxb:``
    and ``sky:``, :func:`_models`), and each spectrum's gain parameters while its gain is on
    (``Response.gain.isOn``); a parameter is free when it is neither frozen nor linked."""
    free = {'model': {}, 'response': {}}
    for dg in range(1, AllData.nGroups + 1):
        for model, prefix in _models(dg):
            for comp in model.componentNames:
                component = getattr(model, comp)
                for name in component.parameterNames:
                    p = getattr(component, name)
                    if not p.frozen and not p.link:
                        free['model'].setdefault(str(dg), {})[f'{prefix}{comp}.{name}'] = _fitted(p)
    for i in range(1, AllData.nSpectra + 1):
        gain = AllData(i).response.gain
        if gain.isOn:
            for name in gain.parameterNames:
                p = getattr(gain, name)
                if not p.frozen and not p.link:
                    free['response'].setdefault(str(i), {})[f'gain.{name}'] = _fitted(p)
    return free


def free_lines(free: dict) -> str:
    """*free* (:func:`free_parameters`) as text, one ``<data group or spectrum> <name> = <value> +/-
    <sigma>`` line each."""
    return '\n'.join(['Free parameters at the best fit:'] + [
        f'  {where} {n} {name} = {fit["value"]} +/- {fit["sigma"]}'
        for part, where in (('model', 'data group'), ('response', 'spectrum'))
        for n, values in free[part].items() for name, fit in values.items()])


def _staged_folders(inst: str, obs_list: list, records, staged: str, *, read_only: bool,
                    kind: str | None = None, check=None) -> list:
    """The staged folder of each ObsID of ``inst`` in ``obs_list``: ``records`` (one record or a list,
    one per ObsID in order, each naming its product's ``recipe.json``) staged below ``staged``. A record
    whose key names another subject than its ObsID, or another product kind than ``kind`` when one is
    given (NICER: ``nicer_spect``'s ``spect``), or one ``check(record)`` refuses (NICER:
    ``NICER.check_spect``), is refused before anything is staged."""
    import storelib

    records = [records] if isinstance(records, dict) else list(records or [])
    if len(records) != len(obs_list):
        raise ValueError(f"the epoch lists {len(obs_list)} {inst} ObsID(s) {list(obs_list)}; pass one record each "
                         f"(the data catalog lists them), got {len(records)}")
    for obs, record in zip(obs_list, records):
        record = storelib.check_record(record)
        if not storelib.is_product(record):
            raise ValueError(f"{inst} {obs}: pass the record of a product (its key ends in recipe.json), "
                             f"not {record['key']}")
        parts = record['key'].split('/')
        if len(parts) < 4 or parts[1] != str(obs):
            raise ValueError(f"{inst} {obs}: the record {record['key']} is a product of {parts[1:2] or '?'}, "
                             f"not of {obs}")
        if kind is not None and parts[0] != kind:
            raise ValueError(f"{inst} {obs}: pass nicer_spect's product ({kind}/{obs}/.../recipe.json, made from "
                             f"nicer_l2's level-2 product), not {record['key']}")
        if check is not None:
            check(record)
    return storelib.stage_in(records, staged, read_only=read_only) if records else []


def freeze_all(thaw=False):
    """Freeze (or thaw) every parameter across all data groups.

    Parameters
    ----------
    thaw : bool
        If True, thaw instead of freeze.
    """
    for dg in range(1, AllData.nGroups + 1):
        m = AllModels(dg)
        for i in range(1, m.nParameters + 1):
            p = m(i)
            if not p.link:
                p.frozen = not thaw


def robust_fit(verbose=True, max_iter_simplex=10, max_iter_leven=100):
    """Replace Fit.perform() with a Simplex → Levenberg-Marquardt strategy.

    Simplex provides derivative-free global exploration; Levenberg-Marquardt
    polishes the result.  The fit method is restored to Levenberg-Marquardt
    after the call.

    Parameters
    ----------
    verbose : bool
        Print per-step and final fit statistics.
    max_iter_simplex : int
        Maximum iterations for the Simplex fit (default 10).
    max_iter_leven : int
        Maximum iterations for the Levenberg-Marquardt fit (default 100).

    Returns
    -------
    stat : float
        Final fit statistic.
    dof : int
        Degrees of freedom.
    """
    methods = [
        ("simplex",       "Simplex",              max_iter_simplex),
        ("leven 10 0.01", "Levenberg-Marquardt",  max_iter_leven),
    ]

    for method_str, label, max_iter in methods:
        Fit.nIterations = max_iter
        Fit.method = method_str
        try:
            Fit.perform()
        except Exception as e:
            if verbose:
                print(f"  [{label}] {e}")
        if verbose:
            print(f"  [{label}]  stat = {Fit.statistic:.4f} / {Fit.dof} dof")

    if verbose:
        print(f"  Final: stat/dof = {Fit.statistic / Fit.dof:.4f}")

    return Fit.statistic, Fit.dof


def inspect_fit(
    spec_groups,
    plot_type='ufspec',
    residuals=('delchi',),
    title='',
    xlim=None,
    xscale='log',
    yscale='log',
    figsize=None,
    legend=True,
    show_model=True,
    show_components=True,
):
    """Plot XSPEC fit results for grouped spectra.

    Parameters
    ----------
    spec_groups : dict
        Mapping of label prefix to list of XSPEC spectrum indices,
        e.g. {'IXPE Det': [5, 6, 7], 'NICER': [3, 4], 'NuSTAR': [1, 2]}.
    plot_type : str
        XSPEC plot type for the main panel: 'ufspec' or 'data'.
    residuals : sequence of str
        Ordered list of residual panel types.  Each entry must be one of
        'delchi' or 'ratio'.  One panel is created per entry.
    title : str
        Figure suptitle.
    xlim : tuple or None
        (xmin, xmax) for the shared x-axis.
    xscale : str
        'log' or 'linear' for the x-axis.
    yscale : str
        'log' or 'linear' for the main spectrum y-axis.
    figsize : tuple or None
        Figure size.  Defaults to (10, 4 + 2*len(residuals)).
    legend : bool
        Whether to call fig.legend() with an outside-right legend.
    show_model : bool
        Whether to overplot the total folded model.
    show_components : bool
        Whether to overplot individual additive model components as dashed
        lines.  Only one copy per component is drawn (from the first
        spectrum of the first group).  Requires Plot.add = True, which is
        set temporarily inside this function.

    Returns
    -------
    fig, axes : matplotlib Figure and list of Axes (spec first, then residuals).
    """
    n_resid = len(residuals)
    if figsize is None:
        figsize = (10, 4 + 2 * n_resid)

    height_ratios = [2] + [1] * n_resid
    fig, axes = plt.subplots(
        nrows=1 + n_resid,
        ncols=1,
        figsize=figsize,
        sharex=True,
        gridspec_kw={'height_ratios': height_ratios},
    )
    if n_resid == 0:
        axes = [axes]

    ax_spec = axes[0]

    # ---- main spectrum panel ----
    # Enable add-component extraction when requested
    _prev_add = Plot.add
    if show_model and show_components:
        Plot.add = True
    Plot(plot_type)

    for label, indices in spec_groups.items():
        for idx in indices:
            E      = Plot.x(idx)
            xerr   = Plot.xErr(idx)
            y      = Plot.y(idx)
            yerr   = Plot.yErr(idx)
            ax_spec.errorbar(
                E, y, xerr=xerr, yerr=yerr,
                fmt='o', ms=2, mew=0.5, elinewidth=0.5,
                capsize=1.5, capthick=0.5, alpha=0.7,
                label=f'{label} {idx}',
            )
            if show_model:
                model_y = Plot.model(idx)
                ax_spec.plot(E, model_y, lw=1, zorder=99, color='r')

    # ---- additive components (one copy each, from first spectrum) ----
    if show_model and show_components:
        _ref_idx = next(iter(next(iter(spec_groups.values()))))
        n_comp = Plot.nAddComps(_ref_idx)
        if n_comp > 0:
            # Retrieve component names from model
            try:
                from xspec import AllData as _AD, AllModels as _AM
                _dg = _AD(_ref_idx).dataGroup
                _m  = _AM(_dg)
                _add_names = [cn for cn in _m.componentNames
                              if getattr(_m, cn).type == 'add']
            except Exception:
                _add_names = []
            _E_ref = np.array(Plot.x(_ref_idx))
            _comp_ls     = ['--', ':', '-.', (0, (3, 1, 1, 1)), (0, (5, 1))]
            _comp_colors = plt.rcParams['axes.prop_cycle'].by_key()['color']
            for ci in range(1, n_comp + 1):
                cname  = _add_names[ci - 1] if ci <= len(_add_names) else f'comp{ci}'
                comp_y = np.array(Plot.addComp(ci, _ref_idx))
                ax_spec.plot(
                    _E_ref, comp_y,
                    ls=_comp_ls[(ci - 1) % len(_comp_ls)],
                    color=_comp_colors[ci % len(_comp_colors)],
                    lw=1, alpha=0.8,
                    label=cname,
                    zorder=97,
                )
        Plot.add = _prev_add

    ax_spec.set_ylabel('Counts s$^{-1}$ keV$^{-1}$')
    ax_spec.set_xscale(xscale)
    ax_spec.set_yscale(yscale)
    if xlim is not None:
        ax_spec.set_xlim(xlim)

    # ---- residual panels ----
    for ax_r, resid_type in zip(axes[1:], residuals):
        Plot(resid_type)
        for label, indices in spec_groups.items():
            for idx in indices:
                E = Plot.x(idx)
                y = Plot.y(idx)
                if resid_type == 'ratio':
                    yerr   = Plot.yErr(idx)
                    xerr   = Plot.xErr(idx)
                    ax_r.errorbar(
                        E, y, xerr=xerr, yerr=yerr,
                        fmt='o', ms=2, mew=0.5, elinewidth=0.5,
                        capsize=1.5, capthick=0.5, alpha=0.7,
                        label=f'{label} {idx}',
                    )
                    ax_r.axhline(1, lw=0.8, color='k')
                    ax_r.set_ylabel('ratio')
                else:  # delchi
                    ax_r.scatter(E, y, s=5, label=f'{label} {idx}')
                    ax_r.axhline(0, lw=0.8, color='k')
                    ax_r.set_ylabel('$\\Delta\\chi$')

        ax_r.set_xlabel('Energy (keV)')

    if title:
        fig.suptitle(title)

    if legend:
        fig.legend(loc='upper right', fontsize='small',
                   bbox_to_anchor=(1.0, 0.95))
        fig.tight_layout(rect=[0, 0, 0.82, 0.95])
    else:
        fig.tight_layout()

    return fig, axes


def group_pha(pha, member, outfile, e_edges, staged=None):
    """Write a grouped copy of the PHA file *member* of the store product *pha*.

    *pha* is a product's record (``{store, bucket, key, version_id}``, its key
    ending in ``recipe.json``) as the data catalog lists it; the product is
    staged below *staged* (default a new temporary folder, ``group_pha-staged-*``,
    kept: the grouped copy names its response there; apart from
    :func:`load_data`'s staged copies, whose NICER and NuSTAR copies it edits;
    the store's ``storelib.stage_in``, every file checked against
    its recorded hash, read-only) and *member*, the file's path inside the product (e.g.
    ``event_l2/<name>_src_pha1q.fits``, one of the files its ``recipe.json``
    lists), is grouped by :func:`group_pha_file`, so a response or background
    file next to it in the product is found.
    Returns what :func:`group_pha_file` returns.
    """
    import storelib

    record = storelib.check_record(pha)
    if not storelib.is_product(record):
        raise ValueError(f"pha: pass the record of a product (its key ends in recipe.json), not {record['key']}")
    import json
    import posixpath

    folder = storelib.stage_in(record, staged or tempfile.mkdtemp(prefix='group_pha-staged-'))[0]
    # The product's own files, as its recipe.json lists them (stage_in checked each against it): a file
    # lying in the staged folder that the product does not list is no member.
    listing = json.loads((folder / 'recipe.json').read_text(encoding='utf-8'))['objects']
    prefix = posixpath.dirname(record['key']) + '/'
    names = sorted(o['key'][len(prefix):] for o in listing if o['key'].startswith(prefix))
    if member not in names:
        raise ValueError(f"member: {member!r} is no file of the product {record['key']}; its files: {names}")
    return group_pha_file(str(folder / member), outfile, e_edges)


def group_pha_file(infile, outfile, e_edges):
    """Write a grouped copy of a PHA file with custom energy bin edges.

    Reads the RMF path from the PHA RESPFILE header, maps e_edges to
    channel indices via the RMF EBOUNDS extension, and writes the result
    to outfile.  Load outfile into XSPEC instead of infile.  A relative
    RESPFILE, ANCRFILE or BACKFILE name that resolves next to infile (the
    rule this function reads the RMF by) is written as that absolute path,
    because XSPEC reads a relative name against its working directory, so
    the copy loads from any working folder.  A response under an
    ixpeobssim CALDB is read, and written into the copy, as
    :func:`resolve_response` finds it; stdout names each such file.

    Parameters
    ----------
    infile : str
        Input PHA file path.
    outfile : str
        Output grouped PHA file path.
    e_edges : sequence of float
        Bin edges in keV, e.g. [2., 3., 4., 5., 6., 8.].

    Example
    -------
    >>> e_bins = [2., 3., 4., 5., 6., 8.]
    >>> q_src = red_ixpe.get_pha_q(f_src)
    >>> q_grp = q_src.replace('.fits', '_grp.fits')
    >>> xspec_help.group_pha_file(q_src, q_grp, e_bins)
    >>> AllData(f'{grp}:{idx} {q_grp}')

    Returns
    -------
    dict
        ``{'products': [{'path', 'caption'}], 'stdout', 'exit_code'}``: the
        grouped file, for a caller that receipts what a tool writes.
    """
    in_dir = os.path.dirname(os.path.abspath(infile))
    with fits.open(infile) as hdul:
        rmf = resolve_response(hdul['SPECTRUM'].header['RESPFILE'])
        if not os.path.isabs(rmf):
            rmf = os.path.join(in_dir, rmf)
        with fits.open(rmf) as rmf_hdul:
            e_lo = rmf_hdul['EBOUNDS'].data['E_MIN'].astype(float)
            e_hi = rmf_hdul['EBOUNDS'].data['E_MAX'].astype(float)
        e_mid = 0.5 * (e_lo + e_hi)
        group = np.zeros(len(e_mid), dtype=np.int16)
        for lo, hi in zip(e_edges[:-1], e_edges[1:]):
            idx = np.where((e_mid >= lo) & (e_mid < hi))[0]
            if len(idx):
                group[idx[0]]  = 1
                group[idx[1:]] = -1
        spec = hdul['SPECTRUM']
        if 'GROUPING' in spec.columns.names:
            spec.data['GROUPING'] = group
        else:
            new_col = fits.Column(name='GROUPING', format='I', array=group)
            new_hdu = fits.BinTableHDU.from_columns(
                spec.columns + fits.ColDefs([new_col]), header=spec.header)
            hdul['SPECTRUM'] = new_hdu
        header = hdul['SPECTRUM'].header
        notes = []
        for key in ('RESPFILE', 'ANCRFILE', 'BACKFILE'):
            name = str(header.get(key, '')).strip()
            if name and not os.path.isabs(name) and os.path.isfile(os.path.join(in_dir, name)):
                header[key] = os.path.join(in_dir, name)
            elif key != 'BACKFILE' and (found := resolve_response(name)) != name:
                import ixpeobssim

                header[key] = found
                notes.append(f'Response: {os.path.basename(infile)} {key}: '
                             f'{os.path.relpath(found, ixpeobssim.IXPEOBSSIM_CALDB)}')
        hdul.writeto(outfile, overwrite=True)
    edges = [float(e) for e in e_edges]
    return {
        'products': [{
            'path': str(outfile),
            'caption': f'{os.path.basename(infile)} grouped at bin edges {edges} keV',
        }],
        'stdout': '\n'.join(filter(None, [
            f'Wrote {outfile}: {infile} grouped with bin edges {edges} keV.', responses_used(notes)])),
        'exit_code': 0,
    }


def rebin_plot(spec_idx, e_edges, plot_type='ufspec'):
    """Extract XSPEC plot data and rebin to custom energy edges.

    For visualisation only — does not affect the fit.  Useful when the
    fit is run on fine channels but you want to display coarse-band points.

    Parameters
    ----------
    spec_idx : int
        XSPEC spectrum index (1-based).
    e_edges : sequence of float
        Bin edges in keV.
    plot_type : str
        XSPEC plot type to call before extraction (default 'ufspec').

    Returns
    -------
    e_cen, y, yerr : np.ndarray
        Band-centre energies, inverse-variance-weighted mean y values,
        and propagated 1-sigma errors.
    """
    Plot(plot_type)
    e    = np.array(Plot.x(spec_idx))
    y    = np.array(Plot.y(spec_idx))
    yerr = np.array(Plot.yErr(spec_idx))
    de   = np.array(Plot.xErr(spec_idx)) * 2   # full channel width

    e_lo_arr = e - de / 2
    e_hi_arr = e + de / 2

    e_cen_out, y_out, yerr_out = [], [], []
    for lo, hi in zip(e_edges[:-1], e_edges[1:]):
        mask = (e_lo_arr >= lo - 1e-6) & (e_hi_arr <= hi + 1e-6)
        if not mask.any():
            continue
        w = 1.0 / yerr[mask] ** 2
        e_cen_out.append(0.5 * (lo + hi))
        y_out.append(np.average(y[mask], weights=w))
        yerr_out.append(1.0 / np.sqrt(w.sum()))
    return np.array(e_cen_out), np.array(y_out), np.array(yerr_out)


def plot_iqu_decomp(
    iqu_groups,
    e_bins,
    show_components=True,
    title_prefix='',
    figsize=(14, 4),
):
    """Plot per-DU Stokes I / Q / U panels with all additive component overlays.

    Creates one figure per DU.  All three Stokes spectra are rebinned to
    ``e_bins`` using inverse-variance weighting.  When ``show_components=True``,
    every additive model component is extracted via ``Plot.addComp`` and drawn
    as a step line (one colour/style per component, consistent across panels).

    Parameters
    ----------
    iqu_groups : dict
        ``{label: [I_idx, Q_idx, U_idx]}`` — 1-based XSPEC spectrum indices
        for each DU, e.g. ``{'DU1': [1, 4, 7], 'DU2': [2, 5, 8], ...}``.
    e_bins : sequence of float
        Energy bin edges in keV, e.g. ``[2., 3., 4., 5., 6., 7., 8.]``.
    show_components : bool
        Overlay all additive model components as step lines (default True).
    title_prefix : str
        Prepended to each figure suptitle, e.g. the observation ID.
    figsize : tuple
        Size of each per-DU figure.

    Returns
    -------
    figs : list of ``(fig, (ax_i, ax_q, ax_u))`` tuples, one per DU label.

    Example
    -------
    >>> figs = xspec_help.plot_iqu_decomp(
    ...     iqu_groups={'DU1': [1, 4, 7], 'DU2': [2, 5, 8], 'DU3': [3, 6, 9]},
    ...     e_bins=np.array([2., 3., 4., 5., 6., 7., 8.]),
    ...     title_prefix='02008401',
    ... )
    """
    Plot.xAxis = 'keV'
    _prev_add = Plot.add
    if show_components:
        Plot.add = True
    Plot('data')

    e_bins  = np.asarray(e_bins)
    e_cen   = 0.5 * (e_bins[:-1] + e_bins[1:])
    e_hw    = 0.5 * (e_bins[1:]  - e_bins[:-1])
    n_bands = len(e_bins) - 1

    # component names from the model of the first I spectrum
    _first_i = int(next(iter(iqu_groups.values()))[0])
    _dg      = AllData(_first_i).dataGroup
    _m       = AllModels(_dg)
    try:
        _add_names = [cn for cn in _m.componentNames
                      if getattr(_m, cn).type == 'add']
    except Exception:
        _add_names = []
    n_comp = Plot.nAddComps(_first_i) if show_components else 0

    _comp_ls     = ['--', ':', '-.', (0, (3, 1, 1, 1)), (0, (5, 1))]
    _comp_colors = plt.rcParams['axes.prop_cycle'].by_key()['color']

    def _rebin(spec_idx):
        """Rebin Plot.y for spec_idx to e_bins; return e_cen, y_rb, yerr_rb."""
        E    = np.array(Plot.x(spec_idx))
        dE   = np.array(Plot.xErr(spec_idx)) * 2
        y    = np.array(Plot.y(spec_idx))
        yerr = np.array(Plot.yErr(spec_idx))
        e_lo = E - dE / 2
        e_hi = E + dE / 2
        y_rb, yerr_rb, x_rb, xerr_rb = [], [], [], []
        for j, (lo, hi) in enumerate(zip(e_bins[:-1], e_bins[1:])):
            mask = (e_lo >= lo - 1e-6) & (e_hi <= hi + 1e-6)
            if mask.any():
                w = 1.0 / yerr[mask] ** 2
                y_rb.append(np.average(y[mask], weights=w))
                yerr_rb.append(1.0 / np.sqrt(w.sum()))
                x_rb.append(e_cen[j])
                xerr_rb.append(e_hw[j])
        return (np.array(x_rb), np.array(xerr_rb),
                np.array(y_rb), np.array(yerr_rb))

    def _rebin_comp(ci, spec_idx):
        """Rebin additive component ci for spec_idx to e_bins."""
        E    = np.array(Plot.x(spec_idx))
        dE   = np.array(Plot.xErr(spec_idx)) * 2
        comp = np.array(Plot.addComp(ci, spec_idx))
        e_lo = E - dE / 2
        e_hi = E + dE / 2
        rb = np.full(n_bands, np.nan)
        for j, (lo, hi) in enumerate(zip(e_bins[:-1], e_bins[1:])):
            mask = (e_lo >= lo - 1e-6) & (e_hi <= hi + 1e-6)
            if mask.any():
                rb[j] = np.average(comp[mask], weights=dE[mask])
        return rb

    figs = []
    for label, (i_idx, q_idx, u_idx) in iqu_groups.items():
        i_idx, q_idx, u_idx = int(i_idx), int(q_idx), int(u_idx)

        fig, (ax_i, ax_q, ax_u) = plt.subplots(1, 3, figsize=figsize,
                                                sharex=True)
        fig.suptitle(f'{title_prefix} {label}'.strip())

        for ax, sidx, stitle in [
            (ax_i, i_idx, 'Stokes I'),
            (ax_q, q_idx, 'Stokes Q'),
            (ax_u, u_idx, 'Stokes U'),
        ]:
            xc, xe, yc, ye = _rebin(sidx)
            ax.errorbar(xc, yc, xerr=xe, yerr=ye,
                        fmt='o', ms=4, color='k', capsize=2)
            ax.set_title(stitle)
            ax.set_xlabel('Energy (keV)')

            if show_components:
                for ci in range(1, n_comp + 1):
                    cname = (_add_names[ci - 1] if ci <= len(_add_names)
                             else f'comp{ci}')
                    rb = _rebin_comp(ci, sidx)
                    ax.step(e_bins[:-1], rb, where='post',
                            ls=_comp_ls[(ci - 1) % len(_comp_ls)],
                            color=_comp_colors[ci % len(_comp_colors)],
                            lw=1.5, label=cname)
            ax.legend(fontsize='small')

        ax_i.set_ylabel('counts s$^{-1}$ keV$^{-1}$')
        fig.tight_layout()
        figs.append((fig, (ax_i, ax_q, ax_u)))

    Plot.add = _prev_add
    return figs


def fit_tbabs_bknpower_polconst_diskbb_polconst_relxillCp(
    indices: dict,
    spec_pref: list[str] = ['NuSTAR', 'NICER', 'IXPE'],
    audit_data: bool = True,
    log_path: str | None = None,
    chatter_level: int = 10,
) -> None:
    """Define and fit the model ``constant * tbabs * bknpower * (polconst*diskbb + polconst*relxillCp)``.

    Sets up the model, assigns initial parameter values, performs the fit, and
    optionally logs the verbose model/fit summary to a file.  The
    cross-calibration constant of the preferred reference instrument is
    frozen to 1; all other instrument constants are freed.

    Parameters
    ----------
    indices : dict
        Return value of :func:`load_data`.  Used to look up data-group
        numbers for each instrument.
    spec_pref : list[str]
        Instrument preference list for the reference constant (frozen to 1).
        The first instrument in this list that appears in *indices* is
        selected.  For example, ``['NuSTAR', 'NICER', 'IXPE']`` tries
        NuSTAR first; if absent, NICER; if absent, IXPE.
    audit_data : bool
        If True (default), print the loaded file paths and count rates for each spectrum
        at the beginning of the log file.
    log_path : str or None
        If given, the verbose ``AllModels.show`` / ``Fit.show`` output (at
        ``chatter_level``) is written to this file via ``Xset.openLog``.
        If None, the output is printed to the notebook.
    chatter_level : int
        XSPEC chatter level used for the logged model/fit summary
        (default 10).  Restored to 5 afterwards.
    """
    if audit_data:
        if log_path is not None:
            _audit_buf = io.StringIO()
            with contextlib.redirect_stdout(_audit_buf):
                audit_paths()
        else:
            audit_paths()

    m1 = Model("constant * tbabs * bknpower * (polconst*diskbb + polconst*relxillCp)")

    # Cross-calibration constants: preferred instrument frozen to 1, all others free
    ref_grp = None
    for inst in spec_pref:
        if inst in indices:
            first_obs = next(iter(indices[inst]))
            first_det = next(iter(indices[inst][first_obs]))
            first_idx = indices[inst][first_obs][first_det][0]
            ref_grp = AllData(first_idx).dataGroup
            break
    for dg in range(1, AllData.nGroups + 1):
        c = AllModels(dg).constant.factor
        if dg == ref_grp:
            c.values = 1.0
            c.frozen = True
        else:
            c.link = ""
            c.frozen = False

    # Initial parameter values
    m1.polconst.psi        = 63.0
    m1.polconst.psi.frozen = False
    m1.polconst_5.psi        = -27.0
    m1.polconst_5.psi.frozen = True
    m1.polconst_5.A          = 0.03
    m1.TBabs.nH              = 0.45
    m1.diskbb.Tin            = 0.43
    m1.diskbb.norm           = 1.3e5
    m1.relxillCp.Incl        = 37
    m1.relxillCp.Incl.frozen = True
    m1.relxillCp.a           = 0.998
    m1.relxillCp.a.frozen    = True
    m1.relxillCp.Rin.values    = [-2.5, 0.05, -6.0, -6.0, -1.0, -1.0]
    m1.relxillCp.Rin.frozen    = False
    m1.relxillCp.Index1.values = [3.0, 0.1, 3.0, 3.0, 5.0, 9.0]
    m1.relxillCp.Index1.frozen = True
    m1.relxillCp.gamma         = 2.0
    m1.relxillCp.gamma.frozen  = False
    m1.relxillCp.logxi         = 3.0
    m1.relxillCp.logN          = 15.0
    m1.relxillCp.logN.frozen   = True
    m1.relxillCp.Afe.values    = [1.0, 0.1, 0.5, 0.5, 2.0, 3.0]
    m1.relxillCp.Afe.frozen    = True
    m1.relxillCp.kTe           = 300.0
    m1.relxillCp.kTe.frozen    = True
    m1.relxillCp.refl_frac     = 1.0

    AllModels.show()
    Fit.perform()
    print(f"Fit statistic: {Fit.statistic}, dof: {Fit.dof}")

    # Verbose model+fit summary, redirected to log if requested
    Xset.chatter = chatter_level
    try:
        if log_path is not None:
            Xset.openLog(log_path)
        AllModels.show()
        Fit.show()
    finally:
        if log_path is not None:
            Xset.closeLog()
        Xset.chatter = 5

    # Prepend audit output so it appears first in the log
    if audit_data and log_path is not None:
        with open(log_path, 'r') as f:
            xspec_content = f.read()
        with open(log_path, 'w') as f:
            f.write(_audit_buf.getvalue())
            f.write(xspec_content)


#: The start of :func:`fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp` (initial values and frozen
#: flags, matching Fit 5 in thermal_emission.ipynb); the manifest declares the same object as the
#: default of the tool's ``start`` argument (a test reads both).
TBFEO_HSS_START = {
    'group1': {
        'plabs.coef': {'values': 1.0, 'frozen': True},
        'polconst.psi': {'values': 63.0, 'frozen': False},
        'polconst_6.psi': {'values': -27.0, 'frozen': True},
        'polconst_6.A': {'values': 0.03},
        'TBfeo.nH': {'values': 0.40, 'frozen': True},
        'diskbb.Tin': {'values': 0.43},
        'diskbb.norm': {'values': 1.3e5},
        'relxillCp.Incl': {'values': 37, 'frozen': True},
        'relxillCp.a': {'values': 0.998, 'frozen': True},
        'relxillCp.Rin': {'values': [-2.5, 0.05, -6.0, -6.0, -1.0, -1.0], 'frozen': False},
        'relxillCp.Index1': {'values': [3.0, 0.1, 3.0, 3.0, 5.0, 9.0], 'frozen': True},
        'relxillCp.gamma': {'values': 2.05, 'frozen': False},
        'relxillCp.logxi': {'values': 3.0},
        'relxillCp.logN': {'values': 15.0, 'frozen': True},
        'relxillCp.Afe': {'values': 7.0, 'frozen': True},
        'relxillCp.kTe': {'values': 100.0, 'frozen': True},
        'relxillCp.refl_frac': {'values': 1.0},
    },
    'reference_group': {
        'constant.factor': {'values': 1.0, 'frozen': True},
        'plabs.index': {'frozen': True},
    },
    'other_groups': {
        'constant.factor': {'frozen': False},
        'plabs.index': {'values': [0.0, 0.1, -3.0, -3.0, 3.0, 3.0], 'frozen': False},
    },
}


def set_start(model, start: dict, *, unlink: bool = False) -> None:
    """Set *model*'s parameters as *start* names them: ``{"<component>.<parameter>": {"values": v,
    "frozen": f}}``, either key optional; ``v`` a number (the value) or XSPEC's list ``[value, delta,
    min, bot, top, max]``. With *unlink*, each named parameter's link is removed first."""
    for name, entry in start.items():
        comp_name, par_name = name.split('.', 1)
        comp = getattr(model, comp_name)
        if unlink:
            getattr(comp, par_name).link = ""
        if 'values' in entry:
            if isinstance(entry['values'], (list, tuple)):
                getattr(comp, par_name).values = list(entry['values'])
            else:
                setattr(comp, par_name, entry['values'])
        if 'frozen' in entry:
            getattr(comp, par_name).frozen = entry['frozen']


def fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp(
    indices: dict,
    spec_pref: list[str] = ['NuSTAR', 'NICER', 'IXPE'],
    audit_data: bool = True,
    log_path: str | None = None,
    chatter_level: int = 10,
    start: dict = TBFEO_HSS_START,
    n_iterations: int = 10,
) -> dict:
    """Define and fit the model ``constant * tbfeo * plabs * (polconst*diskbb + polconst*relxillCp)``.

    Sets up the model, assigns the parameters' start (*start*), performs the fit,
    and optionally logs the verbose model/fit summary to a file.  The reference
    data group selected via *spec_pref* gets ``start['reference_group']``
    (by default its cross-calibration ``constant.factor`` frozen at 1 and its
    ``plabs.index`` frozen); every other data group gets
    ``start['other_groups']``, each named parameter unlinked first (by default
    both freed); then data group 1's model gets ``start['group1']`` (by default
    ``plabs.coef`` frozen at 1.0 on the default-link master and the initial
    values of Fit 5 in thermal_emission.ipynb).

    Parameters
    ----------
    indices : dict
        Return value of :func:`load_data`.  Used to look up data-group
        numbers for each instrument; the fit runs only while the session holds
        the data it names (:func:`check_mark`).
    spec_pref : list[str]
        Instrument preference list for the reference data group.  The first
        instrument in this list that appears in *indices* is selected.  For
        example, ``['NuSTAR', 'NICER', 'IXPE']`` tries NuSTAR first; if absent,
        NICER; if absent, IXPE.
    audit_data : bool
        If True (default), print the loaded file paths and count rates for
        each spectrum at the beginning of the log file.
    log_path : str or None
        If given, the verbose ``AllModels.show`` / ``Fit.show`` output (at
        ``chatter_level``, the log's chatter ``Xset.logChatter``) is written to
        this file via ``Xset.openLog``, and the console stays at its chatter.
        If None, the output is printed to the notebook (console chatter
        ``chatter_level``, restored to 5 afterwards).
    chatter_level : int
        XSPEC chatter level used for the model/fit summary (default 10).
    start : dict
        ``{'group1', 'reference_group', 'other_groups'}``, each as
        :func:`set_start` takes it; default :data:`TBFEO_HSS_START`, which the
        manifest declares as the tool's default.  Each group must name at
        least the parameters the default names (a start that leaves one out
        would fit from XSPEC's own default): otherwise ``ValueError``.
    n_iterations : int
        ``Fit.nIterations`` for the fit (default 10, XSPEC's own), set before
        it, so the result does not depend on an earlier call's setting.

    Returns
    -------
    dict
        ``{'fit_stat', 'dof', 'free', 'stdout', 'exit_code'}`` (``free`` from
        :func:`free_parameters`, also printed in ``stdout``), plus
        ``'products': [{'path', 'caption'}]`` naming the log when *log_path*
        is given, for a caller that receipts what a tool writes.
    """
    check_mark(indices)
    missing = []
    for group, names in TBFEO_HSS_START.items():
        given = start.get(group) if isinstance(start, dict) else None
        lacking = sorted(set(names) - set(given if isinstance(given, dict) else ()))
        if lacking:
            missing.append(f'{group}: {", ".join(lacking)}')
    if missing:
        raise ValueError('start names every parameter the default start names, in each of group1, '
                         'reference_group and other_groups; missing ' + '; '.join(missing) +
                         '. Pass the default start with your change')
    if audit_data:
        if log_path is not None:
            _audit_buf = io.StringIO()
            with contextlib.redirect_stdout(_audit_buf):
                audit_paths()
        else:
            audit_paths()

    m1 = Model("constant * tbfeo * plabs * (polconst*diskbb + polconst*relxillCp)")

    # Pick reference DG from spec_pref
    ref_grp = None
    for inst in spec_pref:
        if inst in indices:
            first_obs = next(iter(indices[inst]))
            first_det = next(iter(indices[inst][first_obs]))
            first_idx = indices[inst][first_obs][first_det][0]
            ref_grp = AllData(first_idx).dataGroup
            break

    # Per-DG cross-calibration constant and plabs.index controls
    for dg in range(1, AllData.nGroups + 1):
        if dg == ref_grp:
            set_start(AllModels(dg), start['reference_group'])
        else:
            set_start(AllModels(dg), start['other_groups'], unlink=True)

    # Data group 1's model: plabs.coef on the default-link master, then the initial values
    set_start(m1, start['group1'])

    AllModels.show()
    Fit.nIterations = n_iterations
    Fit.perform()
    stat, dof = Fit.statistic, Fit.dof
    free = free_parameters()
    print(f"Fit statistic: {stat}, dof: {dof}")

    # The summary goes to the log at chatter_level and leaves the console at its chatter, so the
    # call's printed text holds only what it returns (its $stdout is declared measured).
    if log_path is not None:
        log_chatter = Xset.logChatter
        Xset.logChatter = chatter_level
        Xset.openLog(log_path)
        try:
            AllModels.show()
            Fit.show()
        finally:
            Xset.closeLog()
            Xset.logChatter = log_chatter
    else:
        Xset.chatter = chatter_level
        try:
            AllModels.show()
            Fit.show()
        finally:
            Xset.chatter = 5

    if audit_data and log_path is not None:
        with open(log_path, 'r') as f:
            xspec_content = f.read()
        with open(log_path, 'w') as f:
            f.write(_audit_buf.getvalue())
            f.write(xspec_content)

    result = {
        'stdout': f'Fit statistic: {stat}, dof: {dof}\n{free_lines(free)}',
        'fit_stat': stat,
        'dof': dof,
        'free': free,
        'exit_code': 0,
    }
    if log_path is not None:
        result['stdout'] += f'\nModel and fit summary in {log_path}'
        result['products'] = [{
            'path': str(log_path),
            'caption': ('Fit log of constant*tbfeo*plabs*(polconst*diskbb + '
                        'polconst*relxillCp): model and fit summary'),
        }]
    return result


def inspect_epoch(
    indices: dict,
    e_bins,
    title: str = '',
    xlim: tuple[float, float] = (1.0, 79.0),
    xscale: str = 'log',
    yscale: str = 'log',
    plot_type: str = 'ufspec',
    residuals: tuple = ('delchi', 'ratio'),
):
    """Plot the fit result for one epoch: spectrum panel + per-DU Stokes I/Q/U.

    Combines :func:`inspect_fit` and :func:`plot_iqu_decomp` into a single
    call.  ``spec_groups`` and ``iqu_groups`` are built automatically from
    *indices* (the return value of :func:`load_data`), so only instruments
    present in the epoch appear.

    Parameters
    ----------
    indices : dict
        Return value of :func:`load_data`.
    e_bins : array-like
        Energy bin edges in keV passed to :func:`plot_iqu_decomp`.
    title : str
        Figure suptitle for the spectrum panel; also used as the
        ``title_prefix`` for the per-DU IQU figures.
    xlim : tuple[float, float]
        (xmin, xmax) for the shared x-axis of the spectrum panel
        (default 1–79 keV).
    xscale : str
        X-axis scale for the spectrum panel (default ``'log'``).
    yscale : str
        Y-axis scale for the spectrum panel (default ``'log'``).
    plot_type : str
        XSPEC plot type for the main panel (default ``'ufspec'``).
    residuals : tuple of str
        Residual panel types, each ``'delchi'`` or ``'ratio'``
        (default ``('delchi', 'ratio')``).

    Returns
    -------
    fig : matplotlib Figure
        The spectrum + residuals figure from :func:`inspect_fit`.
    axes : list of Axes
        Axes from *fig* (spectrum panel first, then residual panels).
    figs : list of tuples
        Per-DU ``(fig, (ax_i, ax_q, ax_u))`` tuples from
        :func:`plot_iqu_decomp`.  Empty list if IXPE is not in *indices*.
    """
    Plot.xAxis = 'keV'

    # Build spec_groups: IXPE I-only per DU, then NICER, then NuSTAR
    spec_groups = {}
    if 'IXPE' in indices:
        ixpe_specs = []
        for dus in indices['IXPE'].values():
            for du in ('DU1', 'DU2', 'DU3'):
                if du in dus:
                    ixpe_specs.append(dus[du][0])  # I only
        spec_groups['IXPE Det'] = ixpe_specs
    if 'NICER' in indices:
        nicer_specs = []
        for dets in indices['NICER'].values():
            for specs in dets.values():
                nicer_specs.extend(specs)
        spec_groups['NICER'] = nicer_specs
    if 'NuSTAR' in indices:
        nustar_specs = []
        for dets in indices['NuSTAR'].values():
            for det in ('FPMA', 'FPMB'):
                if det in dets:
                    nustar_specs.extend(dets[det])
        spec_groups['NuSTAR'] = nustar_specs

    fig, axes = inspect_fit(
        spec_groups,
        plot_type=plot_type,
        residuals=residuals,
        title=title,
        xlim=xlim,
        xscale=xscale,
        yscale=yscale,
    )

    # Build iqu_groups and plot per-DU Stokes decomposition (one IXPE obs enforced upstream)
    figs = []
    if 'IXPE' in indices:
        iqu_groups = {}
        for dus in indices['IXPE'].values():
            for du in ('DU1', 'DU2', 'DU3'):
                if du in dus:
                    iqu_groups[du] = dus[du]  # [I, Q, U]
        figs = plot_iqu_decomp(iqu_groups, e_bins, title_prefix=title)

    return fig, axes, figs


def audit_paths():
    rows = []
    for i in range(1, AllData.nSpectra + 1):
        s = AllData(i)

        try: bkg = s.background.fileName
        except Exception: bkg = None

        try:
            rmf = s.response.rmf
            arf = s.response.arf
        except Exception:
            rmf, arf = None, None

        # s.rate -> (net, net standard deviation, total, model) cts/s over noticed channels
        # (checked against the PHA's RATE/STAT_ERR and the folded model; PyXspec's docstring
        # calls [1] a variance)
        try: rate = s.rate
        except Exception: rate = None

        rows.append((i, s.dataGroup, s.fileName, bkg, rmf, arf, rate))

    for r in rows:
        i, dg, pha, bkg, rmf, arf, rate = r
        if rate is not None:
            # The folded model's rate only while a model is defined: the fit_* helpers audit
            # before they set theirs, so the line then names the session's model of the moment.
            model = f", current model={rate[3]:.4g}" if AllModels.sources else ""
            rate_str = (f"net={rate[0]:.4g} ± {rate[1]:.4g} cts/s  "
                        f"(total={rate[2]:.4g}{model})")
        else:
            rate_str = "N/A"
        print(f"\n[{i}] DG={dg}\n  PHA: {pha}\n  BKG: {bkg}\n  RMF: {rmf}\n  ARF/MRF: {arf}\n  Rate: {rate_str}")