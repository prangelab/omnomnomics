import AppKit
import WebKit

func projectFolder(from pasteboard: NSPasteboard) -> URL? {
    let options: [NSPasteboard.ReadingOptionKey: Any] = [.urlReadingFileURLsOnly: true]
    guard let items = pasteboard.readObjects(forClasses: [NSURL.self], options: options),
          items.count == 1, let url = items.first as? URL,
          (try? url.resolvingSymlinksInPath().resourceValues(forKeys: [.isDirectoryKey]).isDirectory) == true
    else { return nil }
    return url
}

final class ProjectDropView: NSView {
    var openFolder: ((URL) -> Void)?

    override func draggingEntered(_ sender: NSDraggingInfo) -> NSDragOperation {
        projectFolder(from: sender.draggingPasteboard) == nil ? [] : .copy
    }

    override func prepareForDragOperation(_ sender: NSDraggingInfo) -> Bool {
        projectFolder(from: sender.draggingPasteboard) != nil
    }

    override func performDragOperation(_ sender: NSDraggingInfo) -> Bool {
        guard let url = projectFolder(from: sender.draggingPasteboard), let openFolder else { return false }
        openFolder(url)
        return true
    }
}

final class ProjectWebView: WKWebView {
    var openFolder: ((URL) -> Void)?

    private func carriesFiles(_ drag: NSDraggingInfo) -> Bool {
        drag.draggingPasteboard.canReadObject(
            forClasses: [NSURL.self], options: [.urlReadingFileURLsOnly: true]
        )
    }

    override func draggingEntered(_ sender: NSDraggingInfo) -> NSDragOperation {
        guard carriesFiles(sender) else { return super.draggingEntered(sender) }
        return projectFolder(from: sender.draggingPasteboard) == nil ? [] : .copy
    }

    override func draggingUpdated(_ sender: NSDraggingInfo) -> NSDragOperation {
        guard carriesFiles(sender) else { return super.draggingUpdated(sender) }
        return projectFolder(from: sender.draggingPasteboard) == nil ? [] : .copy
    }

    override func prepareForDragOperation(_ sender: NSDraggingInfo) -> Bool {
        guard carriesFiles(sender) else { return super.prepareForDragOperation(sender) }
        return projectFolder(from: sender.draggingPasteboard) != nil
    }

    override func performDragOperation(_ sender: NSDraggingInfo) -> Bool {
        guard carriesFiles(sender) else { return super.performDragOperation(sender) }
        guard let url = projectFolder(from: sender.draggingPasteboard), let openFolder else { return false }
        // Keep the drop target alive until AppKit has finished processing the drag.
        DispatchQueue.main.async { openFolder(url) }
        return true
    }
}
