project = 'SpatialMapKit'
author = 'SpatialMapKit contributors'
copyright = '2026, SpatialMapKit contributors'
language = 'zh_CN'
extensions = ['myst_parser', 'sphinx_design', 'sphinx_copybutton']
html_theme = 'furo'
html_title = project
html_static_path = ['_static']
html_css_files = ['atlas.css']
html_copy_source = False
html_show_sourcelink = False
html_theme_options = {
    'navigation_with_keys': True,
    'light_css_variables': {'color-brand-primary': '#095e60', 'color-brand-content': '#006c6e'},
    'dark_css_variables': {'color-brand-primary': '#76e1ce', 'color-brand-content': '#76e1ce'},
}
myst_enable_extensions = ['colon_fence']


def add_language_link(app, docname, source):
    if app.builder.format != "html":
        return
    if app.config.language == "zh_CN":
        target = "../" + ("tutorials" if docname == "index" else docname) + ".html"
        label, lang = "English", "en"
    else:
        page = docname if docname in {"quick", "visium", "hd", "stereo", "xenium", "cosmx", "merfish", "protein", "atac"} else "index"
        target = "zh/" + page + ".html"
        label, lang = "中文教程", "zh-CN"
    title, sep, body = source[0].partition("\n")
    link = f'<a lang="{lang}" hreflang="{lang}" href="{target}">{label}</a>'
    source[0] = title + sep + "\n" + link + "\n" + body


def setup(app):
    app.connect("source-read", add_language_link)
