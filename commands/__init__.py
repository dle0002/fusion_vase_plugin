# Commands registered by the add-in. Each module defines start() and stop().
from .vaseContour import entry as vaseContour

commands = [
    vaseContour,
]


def start():
    for command in commands:
        command.start()


def stop():
    for command in commands:
        command.stop()
