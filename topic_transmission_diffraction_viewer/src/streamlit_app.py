"""Local workspace for comparing current and future UDC simulations."""

from collections import Counter, defaultdict
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
import re
from subprocess import CalledProcessError
from zipfile import BadZipFile
from zlib import error as DecompressionError

import streamlit as st

from transmission_diffraction_viewer.case_compatibility import RULES, evaluate
from transmission_diffraction_viewer.case_workspace import (
    MAX_PACKAGE_MIB, default_results_root, discover, read_package, read_result, result_scene_identity, source_stamp,
)
from transmission_diffraction_viewer.folder_picker import pick_folder
from transmission_diffraction_viewer.local_packages import (
    CACHE_VERSION, current_local_package, ensure_local_package, upgrade_local_package,
)
from transmission_diffraction_viewer.workspace_figure import optical_cases, workspace_page


READ_ERRORS = (OSError, ValueError, KeyError, TypeError, IndexError, AssertionError, BadZipFile, DecompressionError)
RESULTS_DIR_KEY = 'results_directory'
SELECTED_KEY = 'selected_case_groups'
SCENE_LABELS = {'sensor': '像面', 'object': '物面', 'both': '双场景'}
CASE_SEARCH_KEY = 'comparison_case_search'
SHOW_CLEAR_KEY = 'comparison_show_clear'


@st.cache_data(max_entries=12, show_spinner=False)
def load_local(path, stamp, name, cache_version):
    return read_result(path, name=name)


@st.cache_data(max_entries=64, show_spinner=False)
def load_scene_identity(path, stamp):
    return result_scene_identity(path)


@st.cache_data(max_entries=8, show_spinner=False)
def load_upload(data):
    return read_package(data)


@st.cache_data(max_entries=12, show_spinner=False)
def load_local_package(package, stamp):
    return read_package(package.read_bytes())


def read_cached_case(package):
    stat = package.stat()
    return load_local_package(package, (stat.st_mtime_ns, stat.st_size))


def read_local_case(folder, name):
    stamp = source_stamp(folder)
    if package := current_local_package(folder, stamp):
        try:
            return read_cached_case(package)
        except READ_ERRORS:
            pass
    return load_local(folder, stamp, name, CACHE_VERSION)


def read_imported_local_case(folder, name, package):
    case = read_cached_case(package)
    if (case.pupil_preview is None or 'scene_pair' not in case.conditions
            or case.mask_previews is None or not case.mask_previews.all_layers):
        try:
            if upgrade_local_package(folder, name, package):
                return read_cached_case(package)
        except READ_ERRORS:
            pass
    return case


def browse_results():
    try:
        folder = pick_folder(st.session_state[RESULTS_DIR_KEY].strip().strip('"'))
    except (OSError, CalledProcessError):
        st.session_state['results_picker_error'] = '无法打开本机目录选择器，请在路径框中输入目录。'
        return
    if folder:
        st.session_state[RESULTS_DIR_KEY] = folder


def show_local_import(paths, names, local_imports, group_for):
    messages = {'created': '已打包并加入对比', 'updated': '已更新数据包和对比结果',
                'reused': '已复用已有数据包并加入对比'}
    pending = st.multiselect('要打包的本地结果', list(paths), format_func=names.get, placeholder='选择结果…')
    if st.button('打包并加入对比', disabled=not pending, type='primary', width='stretch'):
        selected = list(st.session_state[SELECTED_KEY])
        with st.spinner('正在检查本地结果…'):
            for uid in pending:
                name = names[uid]
                try:
                    package, state = ensure_local_package(paths[uid], name)
                    try:
                        read_cached_case(package)
                    except READ_ERRORS:
                        if state != 'reused':
                            raise
                        package, state = ensure_local_package(paths[uid], name, rebuild=True)
                        read_cached_case(package)
                except READ_ERRORS as error:
                    st.error(f'{name} · 导入失败 · {error}')
                    continue
                group = group_for[uid]
                if state == 'reused' and group in selected and uid in local_imports:
                    st.info(f'{name} · 结果无更新，已在对比中')
                    continue
                local_imports[uid] = (name, package)
                if group not in selected:
                    selected.append(group)
                st.success(f'{name} · {messages[state]}')
        st.session_state[SELECTED_KEY] = selected
    for uid in pending:
        if uid in local_imports:
            name, package = local_imports[uid]
            if package.is_file():
                st.download_button(f'下载 {name} 的 Case 包', data=package.read_bytes,
                                   file_name=f"{name.replace(' · ', '-')}.udc.zip",
                                   mime='application/zip', on_click='ignore', key=f'local-download:{uid}')


def group_results(names, identities):
    candidates = defaultdict(list)
    for uid, (mode, pair) in identities.items():
        if pair and mode in SCENE_LABELS:
            source = 'upload' if uid.startswith('pack:') else 'local'
            candidates[(source, pair)].append(uid)

    groups = {}
    group_for = {}
    for (source, pair), members in candidates.items():
        modes = {identities[uid][0]: uid for uid in members}
        if len(modes) != len(members):
            continue  # Multiple versions of the same scene remain independently selectable.
        key = f'{source}:{pair}'
        first = modes.get('sensor') or modes['object']
        label = names[first].replace(f' · {identities[first][0]} · ', ' · ', 1)
        groups[key] = (label, modes)
        group_for.update(dict.fromkeys(members, key))
    for uid, name in names.items():
        if uid not in group_for:
            mode = identities[uid][0]
            label = name.replace(f' · {mode} · ', ' · ', 1) if mode else name
            groups[uid] = (label, {mode: uid})
            group_for[uid] = uid
    groups = dict(sorted(groups.items(), key=lambda item: [
        int(part) if i % 2 else part
        for i, part in enumerate(re.split(r'(\d+)', item[1][0].casefold()))
    ]))
    return groups, group_for


def set_case_selection(selection):
    st.session_state[SELECTED_KEY] = list(selection)


def toggle_case(uid, checkbox_key):
    selected = st.session_state[SELECTED_KEY]
    if st.session_state[checkbox_key]:
        if uid not in selected:
            set_case_selection([*selected, uid])
    else:
        set_case_selection(item for item in selected if item != uid)


def display_name(uid, label):
    return st.session_state.get(f'group-name:{uid}', '').strip() or label


def show_case_picker(groups, defaults):
    selected = st.session_state[SELECTED_KEY]
    with st.container(horizontal=True, vertical_alignment='center', gap='small'):
        scene = st.segmented_control('成像场景', list(SCENE_LABELS), format_func=SCENE_LABELS.get,
                                     default='both', key='comparison_scene') or 'both'
        st.session_state.setdefault(SHOW_CLEAR_KEY, True)
        show_clear = st.checkbox('显示无遮挡参考', key=SHOW_CLEAR_KEY, persist_state='session')
    summary = '、'.join(display_name(uid, groups[uid][0]) for uid in selected[:8])
    if len(selected) > 8:
        summary += '…'
    st.caption(f'已选 {len(selected)} 个方案' + (f' · {summary}' if summary else ''))
    with st.expander('选择方案'):
        search = st.text_input('搜索方案', key=CASE_SEARCH_KEY, live='500ms',
                               placeholder='搜索方案或显示名称', label_visibility='collapsed')
        query = search.strip().casefold()
        visible = [uid for uid, (label, _) in groups.items()
                   if query in label.casefold() or query in display_name(uid, label).casefold()]
        with st.container(horizontal=True, gap='xsmall'):
            st.button('全选搜索结果' if query else '全选方案', on_click=set_case_selection,
                      args=(list(dict.fromkeys([*selected, *visible])),), disabled=not visible)
            st.button('清空方案', on_click=set_case_selection, args=([],), disabled=not selected)
            st.button('恢复默认选组', on_click=set_case_selection, args=(defaults,))
        if not visible:
            st.info('找不到匹配的方案。')
        columns = st.columns(3, gap='small')
        for i, uid in enumerate(visible):
            label, modes = groups[uid]
            mode = next(iter(modes))
            available = '像面 + 物面' if len(modes) == 2 else (
                f'仅{SCENE_LABELS[mode]}' if mode in SCENE_LABELS else '场景未标注')
            key = f'checked-group:{uid}'
            st.session_state[key] = uid in selected
            columns[i % len(columns)].checkbox(f'{label}（{available}）', key=key, on_change=toggle_case,
                                               args=(uid, key), wrap=True)
    if selected:
        with st.expander('编辑显示名称'):
            for uid in selected:
                label = groups[uid][0]
                key = f'group-name:{uid}'
                st.session_state.setdefault(key, label)
                st.text_input(label, key=key, max_chars=120, persist_state='session')
    return scene, show_clear


def catalog():
    st.sidebar.header('数据来源')
    if RESULTS_DIR_KEY not in st.session_state:
        st.session_state[RESULTS_DIR_KEY] = str(default_results_root())
    directory = st.session_state[RESULTS_DIR_KEY].strip().strip('"')
    root = Path(directory).expanduser()
    root_exists = bool(directory) and root.is_dir()
    folders = discover(root) if root_exists else []
    import_initially_open = st.session_state.setdefault('import_initially_open', not folders)
    with st.sidebar.expander('数据导入', expanded=import_initially_open):
        local_tab, package_tab = st.tabs(['本地结果', 'Case 包'])
        with local_tab:
            path_field, browse_button = st.columns([2, 1], gap='small', vertical_alignment='bottom')
            path_field.text_input('本地结果目录', key=RESULTS_DIR_KEY, help=directory or None)
            browse_button.button('浏览', on_click=browse_results, width='stretch')
            if error := st.session_state.pop('results_picker_error', None):
                st.error(error)
            if directory and not root_exists:
                st.warning('找不到结果目录。')
            elif root_exists and not folders:
                st.info('此目录没有完整的 UDC V2 结果。')
        with package_tab:
            packs = st.file_uploader('上传 UDC Case 包', type='zip',
                                     accept_multiple_files=True, max_upload_size=MAX_PACKAGE_MIB)

    names, paths, identities, imported = {}, {}, {}, {}
    for folder in folders:
        uid = str(folder.resolve())
        parts = folder.relative_to(root).parts or (folder.parent.name, folder.name)
        try:
            identities[uid] = load_scene_identity(folder, source_stamp(folder))
        except READ_ERRORS:
            identities[uid] = ('object' if folder.parent.name == 'object' else None, None)
        mode = identities[uid][0]
        if folder.parent.name == 'object':
            parts = (folder.parent.parent.name, 'object', folder.name)
        elif len(parts) == 1 and folder.name in ('nk', 'specifiedTransmittance', 'direct'):
            parts = (folder.parent.name, mode or 'sensor', folder.name)
        elif len(parts) == 2 and mode:
            parts = (parts[0], mode, parts[1])
        names[uid] = ' · '.join(parts)
        paths[uid] = folder
    local_imports = st.session_state.setdefault('local_result_imports', {})
    for uid, (name, package) in local_imports.items():
        if uid not in names:
            names[uid] = name
            try:
                conditions = read_cached_case(package).conditions
                identities[uid] = conditions.get('scene_mode'), conditions.get('scene_pair')
            except READ_ERRORS:
                identities[uid] = (None, None)
    for pack in packs:
        data = pack.getvalue()
        uid = 'pack:' + sha256(data).hexdigest()
        try:
            case = load_upload(data)
        except READ_ERRORS as error:
            package_tab.error(f'{pack.name}：{error}')
            continue
        imported[uid] = case
        identities[uid] = case.conditions.get('scene_mode'), case.conditions.get('scene_pair')
        names[uid] = f'{case.name} · 导入 ({uid[5:11]})'
    if not names:
        st.info('请在侧栏「数据导入」中选择结果目录或上传 Case 包。')
        st.stop()
    groups, group_for = group_results(names, identities)
    preferred = next((group_for[uid] for uid, name in names.items() if name == 'case9 · sensor · nk'), None)
    defaults = [preferred] if preferred else list(groups)[:2]
    previous = st.session_state.get(SELECTED_KEY, defaults)
    set_case_selection(uid for uid in previous if uid in groups)

    with local_tab:
        if paths:
            st.caption('本地方案可直接在主区选择，也可在此打包。')
            show_local_import(paths, names, local_imports, group_for)

    scene, show_clear = show_case_picker(groups, defaults)
    loaded = []
    missing = []
    for group in st.session_state[SELECTED_KEY]:
        label, modes = groups[group]
        name = display_name(group, label)
        if scene != 'both' and scene not in modes:
            missing.append(name)
            continue
        members = modes.values() if scene == 'both' else [modes[scene]]
        for uid in members:
            try:
                if uid in imported:
                    case = imported[uid]
                elif uid in local_imports:
                    original, package = local_imports[uid]
                    case = read_imported_local_case(Path(uid), original, package)
                else:
                    case = read_local_case(paths[uid], names[uid])
            except READ_ERRORS as error:
                st.error(f'{names[uid]}：{error}')
                continue
            conditions = dict(case.conditions)
            if len(modes) == 2:
                conditions['scene_pair'] = sha256(group.encode()).hexdigest()
            else:
                conditions.pop('scene_pair', None)
            loaded.append(replace(case, name=name, conditions=conditions))
    if missing:
        st.warning(f'暂无{SCENE_LABELS[scene]}结果的已选方案：' + '、'.join(missing))
    return loaded, show_clear


def show_compatibility(cases):
    st.subheader('可比性判定')
    rows = []
    for metric in RULES:
        status, differences, missing = evaluate(cases, metric)
        rows.append({'指标': metric, '判定': status, '差异项': '、'.join(differences) or '—',
                     '缺失项': '、'.join(missing) or '—'})
    counts = Counter(row['判定'] for row in rows)
    st.caption(' · '.join(f'{count} 项{status}' for status, count in counts.items()))
    with st.expander('查看逐项判定和各方案的仿真条件'):
        st.dataframe(rows, hide_index=True, alt='各指标的可比性、不同设置及缺失字段')
        st.dataframe(
            [{'方案': case.name, '场景模式': case.conditions.get('scene_mode'),
              '像距 (mm)': case.conditions.get('image_distance_mm'),
              '画幅宽高 (mm)': str(case.conditions.get('scene_frame_mm') or '—'),
              '入瞳直径 (mm)': case.conditions.get('pupil_mm'),
              '焦距 (mm)': case.conditions.get('focus_mm'), '像元 (μm)': case.conditions.get('pixel_um'),
              '波长范围 (nm) / 点数': str(case.conditions.get('wavelength_range') or '未知'),
              '接收窗口 x/y (μm) / 点数': str(case.conditions.get('window_um') or '未知'),
              '物面步长 (μm)': case.conditions.get('object_step_um'),
              '接收积分': case.conditions.get('receiver'),
              '无遮挡基准 ID': (case.conditions.get('clear') or '未知')[:12],
              '场景 ID': (case.conditions.get('scene') or '未知')[:12]} for case in cases],
            hide_index=True, alt='各方案用于比较的仿真参数')


def main():
    st.set_page_config(page_title='透射衍射对比工作台', layout='wide')
    st.title('透射衍射对比工作台')
    st.caption('选择本地仿真结果或导入 Case 数据包，先检查各指标的比较条件。')
    cases, show_clear = catalog()
    if not cases:
        st.info('请选择至少一个有效方案。')
        return
    brightness_matched = False
    if any(case.matched_scene is not None for case in cases):
        with st.sidebar.expander('显示设置'):
            brightness_matched = st.segmented_control('成像显示', ['同曝光', '亮度匹配'],
                                                     default='同曝光', key='scene_display',
                                                     persist_state='session') == '亮度匹配'
    optics_only = optical_cases(cases)
    if len(optics_only) < len(cases):
        st.caption('双模式成像按 sensor 在上、object 在下显示。光学图表采用 object 结果。')
    if len(optics_only) > 1:
        show_compatibility(optics_only)
    try:
        page = workspace_page(cases, show_clear, brightness_matched)
    except ValueError as error:
        st.error(str(error))
        return
    st.iframe(page, height=760, alt='所选方案的掩膜、物面入瞳、PSF、MTF、通量、拖尾与场景成像总图')


main()
