[app]
title = TRIBOCONTATO HIPOIDE
package.name = tribocontato
package.domain = org.tribocontato
source.dir = .
source.include_exts = py,png,jpg
source.exclude_patterns = gerar_tribo_android.py
version = 1.0
requirements = python3,kivy==2.3.0
orientation = portrait
fullscreen = 0
icon.filename = %(source.dir)s/icon.png
presplash.filename = %(source.dir)s/presplash.png
android.permissions =
android.api = 33
android.minapi = 24
android.archs = arm64-v8a, armeabi-v7a
android.accept_sdk_license = True
android.allow_backup = False

[buildozer]
log_level = 2
warn_on_root = 1
